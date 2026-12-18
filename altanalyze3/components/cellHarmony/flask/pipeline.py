from __future__ import annotations

from altanalyze3.components.model_registry.registry import write_run_provenance, read_result_provenance

from datetime import datetime
import json
import os
from pathlib import Path
import re
import zipfile
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats
import scipy.sparse as sp

from altanalyze3.components.cellHarmony import cellHarmony_differential, cellHarmony_lite
from altanalyze3.components.cellHarmony.marker_input_recovery import prepare_marker_input, RecoveryUnavailable
from altanalyze3.components.fastComm.api import FastCommParams, run_fastcomm
from altanalyze3.components.fastComm.benchmark import FastCommBenchmarkParams, run_benchmark as run_fastcomm_benchmark
from altanalyze3.components.fastComm.reporting import ExemplarReportParams, write_exemplar_report
from altanalyze3.components.rna2cnv.main import FastCNVParams, bundled_gene_coordinates, run_fastcnv
from altanalyze3.components.rna2adt.api import load_bundle as load_rna2adt_bundle
from altanalyze3.components.rna2lipid.api import load_bundle as load_rna2lipid_bundle
from altanalyze3.components.rna2metabolite.api import load_bundle as load_rna2metabolite_bundle
from altanalyze3.components.rna2lipid.aml.api import load_bundle as load_rna2lipid_aml_bundle
from altanalyze3.components.rna2grn.api import load_bundle as load_rna2grn_bundle
from altanalyze3.components.visualization import NetPerspective, approximate_umap as approx_mod, marker_heatmap_h5ad as marker_mod

from .job_manager import JobStore


from altanalyze3.components.cellHarmony.modalities import (
    MODALITY_DEFINITIONS as _MODALITY_DEFINITIONS,
    normalize_modality_id as _normalize_modality_id,
    modality_artifacts as _modality_artifacts,
)

_POOLED_OVERALL_LABEL = "Pooled overall"


def _flatten_matrix(x) -> np.ndarray:
    if sp.issparse(x):
        return np.asarray(x.todense()).ravel()
    arr = np.asarray(x)
    return arr.ravel()


def _normalize_h5ad_compression(value: Optional[str]) -> Optional[str]:
    raw = str(value or "").strip().lower()
    if not raw or raw in {"none", "off", "false", "null"}:
        return None
    if raw in {"lzf", "gzip"}:
        return raw
    return "lzf"


def _env_truthy(name: str, default: bool = False) -> bool:
    raw = os.environ.get(name)
    if raw is None:
        return default
    return str(raw).strip().lower() in {"1", "true", "yes", "on"}


def _close_backed_adata(adata: Optional[ad.AnnData]) -> None:
    if adata is None:
        return
    try:
        if getattr(adata, "isbacked", False):
            adata.file.close()
    except Exception:
        pass




def _modality_definition(modality_id: object) -> Dict[str, object]:
    normalized = _normalize_modality_id(modality_id)
    return dict(_MODALITY_DEFINITIONS.get(normalized, _MODALITY_DEFINITIONS["rna"]))


def _reference_impute_modalities(reference_entry: Dict) -> List[str]:
    values = reference_entry.get("impute_modalities") or []
    normalized: List[str] = []
    seen: set[str] = set()
    for value in values:
        modality_id = _normalize_modality_id(value, default="")
        if modality_id and modality_id not in seen and modality_id in _MODALITY_DEFINITIONS:
            seen.add(modality_id)
            normalized.append(modality_id)
    return normalized


def _selected_impute_modality(meta: Dict, reference_entry: Dict) -> Optional[str]:
    mods = _selected_impute_modalities(meta, reference_entry)
    return mods[0] if mods else None


def _selected_impute_modalities(meta: Dict, reference_entry: Dict) -> List[str]:
    """All user-requested impute modalities supported by the reference (multi-select)."""
    qc = meta.get("qc") or {}
    requested = qc.get("impute_modalities")
    if requested is None:
        single = qc.get("impute_modality")
        requested = [single] if single and str(single) != "none" else []
    if isinstance(requested, str):
        requested = [requested]
    supported = _reference_impute_modalities(reference_entry)   # ordered
    # "all" -> every modality the reference supports
    if any(str(value).strip().lower() == "all" for value in requested):
        return list(supported)
    supported_set = set(supported)
    out: List[str] = []
    for value in requested:
        modality_id = _normalize_modality_id(value, default="")
        if modality_id and modality_id in supported_set and modality_id not in out:
            out.append(modality_id)
    return out


def _reference_impute_config(reference_entry: Dict, modality: object) -> Dict[str, object]:
    configs = reference_entry.get("impute_config") or {}
    if not isinstance(configs, dict):
        return {}
    normalized = _normalize_modality_id(modality, default="")
    if not normalized:
        return {}
    entry = configs.get(normalized) or configs.get(str(modality))
    return dict(entry) if isinstance(entry, dict) else {}


def _modalities_payload(selected_modalities: Optional[List[str]] = None) -> Dict[str, object]:
    ordered = ["rna"]
    for modality_id in selected_modalities or []:
        normalized = _normalize_modality_id(modality_id, default="")
        if normalized and normalized not in ordered and normalized in _MODALITY_DEFINITIONS:
            ordered.append(normalized)
    if "grn" in ordered and "grn_tf" not in ordered:
        ordered.append("grn_tf")
    return {
        "default": "rna",
        "available": [_modality_definition(modality_id) for modality_id in ordered],
    }


def _normalize_expression_scale(value: object, *, default: str = "") -> str:
    from ..imputed_scale import normalize_scale
    return normalize_scale(value) or default


def _strip_modality_prefix(name: object) -> str:
    value = str(name or "").strip()
    if not value:
        return value
    match = re.match(r"^[A-Za-z0-9]+[A-Za-z0-9_-]*\.(.+)$", value)
    if match:
        return match.group(1)
    return value


def _make_unique_feature_names(values: List[str]) -> List[str]:
    counts: Dict[str, int] = {}
    unique: List[str] = []
    for value in values:
        if value not in counts:
            counts[value] = 1
            unique.append(value)
        else:
            suffix = counts[value]
            unique.append(f"{value}.{suffix}")
            counts[value] += 1
    return unique


def _resolve_log_base(value: object, *, default: float) -> float:
    from ..imputed_scale import log_base_value
    return log_base_value(value, default=default)


def _attach_imputed_expression_metadata(
    adata: ad.AnnData,
    prediction_matrix: np.ndarray,
    *,
    expression_scale: object,
    log_base: object = None,
    log_pseudocount: object = None,
) -> Dict[str, object]:
    from ..imputed_scale import prediction_encoding, inverse_predictions
    scale = _normalize_expression_scale(expression_scale, default="")
    info: Dict[str, object] = {"expression_scale": scale or "unknown"}
    adata.uns["expression_scale"] = scale or "unknown"
    if scale in {"native_relative_log2", "log2", "log2p1"}:
        base = _resolve_log_base(log_base, default=2.0)
        adata.uns["log_base"] = base
        info["log_base"] = base
        if scale != "log2" or log_pseudocount is not None:
            offset = (0.0 if scale == "native_relative_log2" else 1.0 if scale == "log2p1"
                      else float(log_pseudocount))
            adata.uns["log_pseudocount"] = offset
        if log_pseudocount is not None:
            adata.uns["log_pseudocount"] = float(log_pseudocount)
    elif scale == "log1p":
        base = _resolve_log_base(log_base, default=float(np.e))
        adata.uns["log1p"] = {"base": base}
        adata.uns["log_base"] = base
        adata.uns["log_pseudocount"] = 1.0 if log_pseudocount is None else float(log_pseudocount)
    elif scale != "linear":
        info["target_encoding_complete"] = False
        adata.uns["target_encoding_complete"] = False
        return info
    if scale == "log2" and log_pseudocount is None:
        # A model can still be displayed on its supplied scale, but a bare
        # "log2" declaration does not justify a fabricated linear layer.
        info["target_encoding_complete"] = False
        adata.uns["target_encoding_complete"] = False
        return info
    encoding = prediction_encoding(adata)
    adata.uns["target_encoding_complete"] = True
    info.update(target_encoding_complete=True)
    if encoding[1] is not None:
        info.update(log_base=encoding[1], log_pseudocount=encoding[2])
    # Preserve the float64 transform's rounding without holding a float64 copy
    # of a cells-by-features matrix. Only the final float32 layer is retained.
    positive_lipid = (scale == 'log2p1' and adata.uns.get('prediction_target_scale') == 'native_relative_log2')
    result = np.empty(prediction_matrix.shape, dtype=np.float64 if positive_lipid else np.float32)
    step = max(1, 2_000_000 // max(1, prediction_matrix.shape[1]))
    for start in range(0, len(result), step):
        result[start:start + step] = inverse_predictions(prediction_matrix[start:start + step], encoding)
    if not np.isfinite(result).all() or (encoding[1] is not None and encoding[2] == 0 and np.any(result <= 0)):
        raise ValueError("Abundance export overflow/underflow; do not clip or fill predictions.")
    adata.layers["counts"] = result
    if scale == "native_relative_log2" or positive_lipid:
        adata.uns.setdefault("abundance_units", "relative; lipid-specific reference baselines")
        adata.uns["BH_policy"] = "full_panel_no_abundance_filter"
        info.update(abundance_units=adata.uns["abundance_units"], BH_policy=adata.uns["BH_policy"])
    return info


def _build_imputed_lipid_adata(
    query_adata: ad.AnnData,
    reference_entry: Optional[Dict[str, object]] = None,
) -> tuple[ad.AnnData, Dict[str, object]]:
    # The reference may name its own tissue-specific lipid bundle. When it does
    # not, rna2lipid's DEFAULT_BUNDLE_PATH is used, which is the human lung
    # sparse lipid-by-lipid model.
    impute_config = _reference_impute_config(reference_entry or {}, "lipids")
    bundle_path = impute_config.get("bundle_path")
    bundle = load_rna2lipid_bundle(bundle_path) if bundle_path else load_rna2lipid_bundle()
    if getattr(bundle, "metadata", {}).get("model_object_class") == "lung_bulk_CPM_evaluation":
        raise ValueError("The CPM lung model is restricted to internal bulk evaluations. "
                         "Use the registered lung lipid-share model for scALABLE.")
    native_log2 = getattr(bundle, "metadata", {}).get("target_scale") == "native_relative_log2"
    configured_scale = _normalize_expression_scale(impute_config.get("expression_scale"))
    if configured_scale and native_log2 and configured_scale != 'log2p1':
        raise ValueError("The selected lipid bundle and reference target encoding disagree. "
                         "Native lipid model targets must be exported as positive log2(1+abundance), declared log2p1.")
    prediction_kwargs = {}
    if native_log2:
        prediction_kwargs['output_space'] = 'log2p1'
    if native_log2 and "log1p" in query_adata.uns:
        # scALABLE normalizes counts to CP10k and records the actual log base.
        # Convert only that declared log representation, preserving counts,
        # observations and every gene. Natural log uses Scanpy's base=None.
        declared_base = query_adata.uns["log1p"].get("base")
        prediction_kwargs["input_log_base"] = float(np.e if declared_base is None else declared_base)
    if bundle.metadata.get("require_complete_RNA_inputs"):
        input_total = query_adata.uns.get("RNA_normalization_target_sum")
        if input_total is None:
            raise ValueError("The lipid model requires a recorded RNA normalization total. "
                             "Use the original counts or declare the verified full-library total for pre-normalized RNA.")
        if "log1p" not in query_adata.uns:
            raise ValueError("The lipid model requires RNA log-transform metadata with the normalization total.")
        prediction_kwargs["input_normalization_target_sum"] = float(input_total)
    prediction = bundle.predict_from_adata(query_adata, **prediction_kwargs)
    prediction_df = prediction.predictions.reindex(query_adata.obs_names)
    prediction_matrix = prediction_df.to_numpy(dtype=np.float64 if native_log2 else np.float32)

    if not np.isfinite(prediction_matrix).all():
        raise ValueError("Nonfinite lipid predictions; do not silently fill or discard them.")
    negative_values = int(np.count_nonzero(prediction_matrix < 0))
    clipped_negative_values = 0
    if not native_log2:
        # Retain the explicitly selected historical bundle's export behavior.
        clipped_negative_values = negative_values
        prediction_matrix = np.maximum(prediction_matrix, 0.0)

    lipid_var_names = pd.Index([str(value) for value in prediction_df.columns], dtype=str)
    lipid_var = pd.DataFrame(index=lipid_var_names)
    lipid_var["features"] = lipid_var_names.astype(str)
    lipid_var["feature_type"] = "lipid"

    lipid_adata = ad.AnnData(
        X=prediction_matrix,
        obs=query_adata.obs.copy(),
        var=lipid_var,
    )
    if native_log2:
        from altanalyze3.components.rna2lipid.output_scale import cptt_metadata
        lipid_adata.uns.update(cptt_metadata())
        if np.any(prediction_matrix<=0):
            raise ValueError('Lipid expression output must be positive log2(1+abundance); do not clip.')
    scale_info = _attach_imputed_expression_metadata(
        lipid_adata,
        prediction_matrix,
        expression_scale="log2p1" if native_log2 else _normalize_expression_scale(
            impute_config.get("expression_scale", "log2"), default="log2"
        ),
        log_base=impute_config.get("log_base", 2.0),
        log_pseudocount=1.0 if native_log2 else impute_config.get("log_pseudocount"),
    )
    for key in ("X_umap",):
        if key in query_adata.obsm:
            lipid_adata.obsm[key] = np.asarray(query_adata.obsm[key]).copy()
    if "lineage_order" in getattr(query_adata, "uns", {}):
        lipid_adata.uns["lineage_order"] = list(query_adata.uns["lineage_order"])
    lipid_adata.uns["modality"] = "lipids"
    lipid_adata.uns["feature_label"] = "lipid"
    summary = dict(prediction.summary)
    summary.update(scale_info)
    summary["clipped_negative_values"] = clipped_negative_values
    summary["negative_lipid_expression_values"] = negative_values
    lipid_adata.uns["prediction_summary"] = summary
    return lipid_adata, summary


def _build_imputed_adt_adata(
    query_adata: ad.AnnData,
    reference_entry: Dict[str, object],
    cluster_obs_col: Optional[str] = None,
) -> tuple[ad.AnnData, Dict[str, object]]:
    impute_config = _reference_impute_config(reference_entry, "adt")
    expression_scale = _normalize_expression_scale(impute_config.get("expression_scale", "log1p"), default="log1p")
    bundle_path = impute_config.get("bundle_path")
    bundle = load_rna2adt_bundle(bundle_path) if bundle_path else load_rna2adt_bundle()
    if cluster_obs_col is not None and cluster_obs_col in query_adata.obs.columns:
        prediction = bundle.predict_from_adata(query_adata, cluster_obs_col=cluster_obs_col)
    else:
        prediction = bundle.predict_from_adata(query_adata)
    prediction_df = prediction.predictions.reindex(query_adata.obs_names)
    prediction_matrix = np.asarray(prediction_df.to_numpy(dtype=np.float32), dtype=np.float32)
    clipped_negative_values = 0
    if expression_scale in {"log1p", "linear"}:
        clipped_negative_values = int(np.count_nonzero(prediction_matrix < 0))
        if clipped_negative_values:
            prediction_matrix = np.maximum(prediction_matrix, 0.0)

    adt_var_names = pd.Index(
        _make_unique_feature_names([_strip_modality_prefix(value) for value in prediction_df.columns]),
        dtype=str,
    )
    adt_var = pd.DataFrame(index=adt_var_names)
    adt_var["features"] = adt_var_names.astype(str)
    adt_var["raw_feature_name"] = pd.Index([str(value) for value in prediction_df.columns], dtype=str)
    adt_var["feature_type"] = "ADT"

    adt_adata = ad.AnnData(
        X=prediction_matrix,
        obs=query_adata.obs.copy(),
        var=adt_var,
    )
    # Keep X on the native ADT prediction scale and attach a pseudo-linear
    # layer only when the reference declares how these values are encoded.
    scale_info = _attach_imputed_expression_metadata(
        adt_adata,
        prediction_matrix,
        expression_scale=expression_scale,
        log_base=impute_config.get("log_base", "e"),
        log_pseudocount=impute_config.get("log_pseudocount"),
    )
    for key in ("X_umap",):
        if key in query_adata.obsm:
            adt_adata.obsm[key] = np.asarray(query_adata.obsm[key]).copy()
    if "lineage_order" in getattr(query_adata, "uns", {}):
        adt_adata.uns["lineage_order"] = list(query_adata.uns["lineage_order"])
    adt_adata.uns["modality"] = "adt"
    adt_adata.uns["feature_label"] = "ADT"
    summary = dict(prediction.summary)
    summary.update(scale_info)
    summary["clipped_negative_values"] = clipped_negative_values
    adt_adata.uns["prediction_summary"] = summary
    return adt_adata, summary


# --------------------------------------------------------------------------- #
# AML imputation modalities (metabolite, lipid, GRN) — pseudobulk-trained, so
# imputed per (sample x cell-state) pseudobulk and broadcast to cells.
# --------------------------------------------------------------------------- #
_PB_SAMPLE_COLS = ("scalable_upload", "sample", "Sample", "library", "Library", "orig.ident", "dataset", "Dataset")


def _pseudobulk_group_key(obs: pd.DataFrame, cluster_obs_col: Optional[str]) -> pd.Series:
    """Per-cell (sample x cell-state) group label used to form pseudobulks."""
    if cluster_obs_col and cluster_obs_col in obs.columns:
        cstate = obs[cluster_obs_col].astype(str)
    else:
        cstate = pd.Series("all", index=obs.index)
    sample_col = next((c for c in _PB_SAMPLE_COLS if c in obs.columns), None)
    sample = obs[sample_col].astype(str) if sample_col else pd.Series("all", index=obs.index)
    return sample.str.cat(cstate, sep="|")


def _impute_pseudobulk_predictions(query_adata, bundle, cluster_obs_col, *, broadcast=True):
    """Sum counts per (sample x cell-state) pseudobulk -> CP10k+log1p inside the bundle ->
    impute -> broadcast each pseudobulk's vector back to its cells. Returns (cells x features
    DataFrame, summary)."""
    key = _pseudobulk_group_key(query_adata.obs, cluster_obs_col)
    layer = "counts" if "counts" in getattr(query_adata, "layers", {}) else None
    added = "_pb_group" not in query_adata.obs.columns
    query_adata.obs["_pb_group"] = key.values
    try:
        result = bundle.predict_from_adata(
            query_adata, groupby="_pb_group", layer=layer, normalized=(layer is None))
    finally:
        if added and "_pb_group" in query_adata.obs.columns:
            del query_adata.obs["_pb_group"]
    per_cell = result.predictions.reindex(key.values) if broadcast else None
    if per_cell is not None:
        per_cell.index = query_adata.obs_names
    return per_cell, result.predictions, dict(result.summary)


def _finalize_imputed_adata(query_adata, per_cell_df, *, modality_id, feature_label,
                            feature_type, expression_scale, log_base, base_summary, log_pseudocount=None):
    matrix = np.nan_to_num(np.asarray(per_cell_df.to_numpy(dtype=np.float32), dtype=np.float32), nan=0.0)
    var_names = pd.Index(_make_unique_feature_names([str(v) for v in per_cell_df.columns]), dtype=str)
    var = pd.DataFrame(index=var_names)
    var["features"] = var_names.astype(str)
    var["raw_feature_name"] = pd.Index([str(v) for v in per_cell_df.columns], dtype=str)
    var["feature_type"] = feature_type
    adata = ad.AnnData(X=matrix, obs=query_adata.obs.copy(), var=var)
    scale_info = _attach_imputed_expression_metadata(
        adata, matrix,
        expression_scale=_normalize_expression_scale(expression_scale, default="linear"),
        log_base=log_base, log_pseudocount=log_pseudocount)
    for key in ("X_umap",):
        if key in query_adata.obsm:
            adata.obsm[key] = np.asarray(query_adata.obsm[key]).copy()
    if "lineage_order" in getattr(query_adata, "uns", {}):
        adata.uns["lineage_order"] = list(query_adata.uns["lineage_order"])
    adata.uns["modality"] = modality_id
    adata.uns["feature_label"] = feature_label
    summary = dict(base_summary or {})
    summary.update(scale_info)
    adata.uns["prediction_summary"] = summary
    return adata, summary


def _stream_pseudobulk_viewer(query, predictions, cluster_col, cfg, modality, summary, path, compression):
    from .disk_predictions import PredictionWriter
    template, summary = _finalize_imputed_adata(
        query[:0], predictions.iloc[:0], modality_id=modality, feature_label=modality,
        feature_type=modality, expression_scale=cfg.get('expression_scale', 'log2'),
        log_base=cfg.get('log_base', '2'), log_pseudocount=cfg.get('log_pseudocount'), base_summary=summary)
    keys = _pseudobulk_group_key(query.obs, cluster_col)
    profiles = np.nan_to_num(predictions.to_numpy(dtype=np.float32), nan=0.0)
    profile_codes = predictions.index.get_indexer(keys).astype(np.int32)
    if np.any(profile_codes < 0):
        profile_codes[profile_codes < 0] = len(profiles)
        profiles = np.vstack([profiles, np.zeros((1, profiles.shape[1]), dtype=np.float32)])
    template.uns['broadcast_profiles'] = profiles
    template.uns['broadcast_profile_codes'] = profile_codes
    writer = PredictionWriter(path, query.obs, template.var, dict(template.uns),
                              {k: np.asarray(query.obsm[k]) for k in ('X_umap',) if k in query.obsm},
                              compression=compression, expression_scale=template.uns['expression_scale'],
                              log_base=cfg.get('log_base', '2'))
    try:
        for start in range(0, query.n_obs, 1024):
            writer.append(predictions.reindex(keys.iloc[start:start + 1024]).to_numpy(dtype=np.float32))
        writer.close()
    except BaseException:
        writer.abort()
        raise
    return _read_differential_h5ad(path, disk_backed=True), summary


def _build_imputed_metabolite_adata(query_adata, reference_entry, cluster_obs_col=None,
                                    *, output_path=None, compression='lzf'):
    """Returns (viewer_adata, diff_pseudobulk_adata, summary). Viewer = per-cell broadcast;
    differential = (sample x cell-state) pseudobulk so the group test has samples as replicates."""
    cfg = _reference_impute_config(reference_entry, "metabolite")
    bundle_path = cfg.get("bundle_path")
    bundle = load_rna2metabolite_bundle(bundle_path) if bundle_path else load_rna2metabolite_bundle()
    per_cell, group_pred, summary = _impute_pseudobulk_predictions(query_adata, bundle, cluster_obs_col,
                                                               broadcast=output_path is None)
    if output_path is None:
        viewer, summary = _finalize_imputed_adata(
            query_adata, per_cell, modality_id="metabolite", feature_label="metabolite",
            feature_type="metabolite", expression_scale=cfg.get("expression_scale", "log2"),
            log_base=cfg.get("log_base", "2"), log_pseudocount=cfg.get("log_pseudocount"), base_summary=summary)
    else:
        viewer, summary = _stream_pseudobulk_viewer(query_adata, group_pred, cluster_obs_col, cfg,
                                                   'metabolite', summary, output_path, compression)
    diff = _build_pseudobulk_differential_adata(
        query_adata, group_pred, cluster_obs_col, feature_type="metabolite", modality_id="metabolite",
        expression_scale=cfg.get("expression_scale", "log2"), log_base=cfg.get("log_base", 2),
        log_pseudocount=cfg.get("log_pseudocount"))
    diff.uns["prediction_summary"] = dict(summary)
    return viewer, diff, summary


def _build_imputed_lipid_aml_adata(query_adata, reference_entry, cluster_obs_col=None,
                                  *, output_path=None, compression='lzf'):
    """Returns (viewer_adata, diff_pseudobulk_adata, summary). See metabolite builder."""
    cfg = _reference_impute_config(reference_entry, "lipid")
    bundle_path = cfg.get("bundle_path")
    bundle = load_rna2lipid_aml_bundle(bundle_path) if bundle_path else load_rna2lipid_aml_bundle()
    per_cell, group_pred, summary = _impute_pseudobulk_predictions(query_adata, bundle, cluster_obs_col,
                                                               broadcast=output_path is None)
    if output_path is None:
        viewer, summary = _finalize_imputed_adata(
            query_adata, per_cell, modality_id="lipid", feature_label="lipid",
            feature_type="lipid", expression_scale=cfg.get("expression_scale", "log2"),
            log_base=cfg.get("log_base", "2"), log_pseudocount=cfg.get("log_pseudocount"), base_summary=summary)
    else:
        viewer, summary = _stream_pseudobulk_viewer(query_adata, group_pred, cluster_obs_col, cfg,
                                                   'lipid', summary, output_path, compression)
    diff = _build_pseudobulk_differential_adata(
        query_adata, group_pred, cluster_obs_col, feature_type="lipid", modality_id="lipid",
        expression_scale=cfg.get("expression_scale", "log2"), log_base=cfg.get("log_base", 2),
        log_pseudocount=cfg.get("log_pseudocount"))
    diff.uns["prediction_summary"] = dict(summary)
    return viewer, diff, summary


def _grn_tf_activity_per_cell(query_adata, edge_ids) -> pd.DataFrame:
    """Per-cell TF (regulon) activity = summed activity of the TF's target genes in the cell,
    standardized against size-matched background (an enrichment score; SCENIC/VISION-analogous).
    Regulon membership comes from the imputed GRN edges; activity is scored per cell against the
    cell's own normalized expression, giving true per-cell variation."""
    tf = np.array([str(e).split("|")[0] for e in edge_ids])
    tgt = np.array([str(e).split("|")[1] for e in edge_ids])
    genes = list(query_adata.var_names)
    gidx = {g: i for i, g in enumerate(genes)}
    X = query_adata.X
    Xcsc = X.tocsc() if sp.issparse(X) else np.asarray(X, dtype=np.float64)
    mu = np.asarray(Xcsc.mean(axis=0)).ravel()
    if sp.issparse(Xcsc):
        sq = np.asarray(Xcsc.multiply(Xcsc).mean(axis=0)).ravel()
    else:
        sq = (Xcsc ** 2).mean(axis=0)
    sd = np.sqrt(np.maximum(sq - mu ** 2, 1e-12))
    tfs = sorted(set(tf.tolist()))
    out = np.zeros((query_adata.n_obs, len(tfs)), np.float32)
    for k, t in enumerate(tfs):
        cols = [gidx[g] for g in tgt[tf == t] if g in gidx]
        if not cols:
            continue
        sub = Xcsc[:, cols]
        sub = sub.toarray() if sp.issparse(sub) else np.asarray(sub)
        z = (sub - mu[cols][None, :]) / sd[cols][None, :]
        out[:, k] = (z.sum(axis=1) / np.sqrt(len(cols))).astype(np.float32)
    return pd.DataFrame(out, index=query_adata.obs_names, columns=tfs)


def _build_pseudobulk_differential_adata(query_adata, group_pred_df, cluster_obs_col, *,
                                         feature_type, modality_id, expression_scale="linear",
                                         log_base=None, log_pseudocount=None):
    """Pseudobulk-level AnnData (one row per sample x cell-state pseudobulk) for a CORRECT
    group differential with SAMPLES as replicates (not cells). group_pred_df: index = group
    keys 'sample|cellstate', columns = features. Carries uns['pseudobulk_method']='pseudobulk'
    so run_de_for_comparisons uses the moderated t-test (N = samples per cell state)."""
    key = _pseudobulk_group_key(query_adata.obs, cluster_obs_col)
    rep = query_adata.obs.copy(); rep["_pb_group"] = key.values
    grp_obs = rep.groupby("_pb_group", observed=True).first().reindex(group_pred_df.index)
    grp_obs = grp_obs.drop(columns=[c for c in ("_pb_group",) if c in grp_obs.columns], errors="ignore")
    if cluster_obs_col and cluster_obs_col not in grp_obs.columns:
        grp_obs[cluster_obs_col] = [str(g).split("|", 1)[-1] for g in group_pred_df.index]
    var_names = pd.Index(_make_unique_feature_names([str(v) for v in group_pred_df.columns]), dtype=str)
    var = pd.DataFrame(index=var_names)
    var["features"] = var_names.astype(str)
    var["raw_feature_name"] = pd.Index([str(v) for v in group_pred_df.columns], dtype=str)
    var["feature_type"] = feature_type
    X = np.nan_to_num(group_pred_df.to_numpy(dtype=np.float32), nan=0.0)
    adata = ad.AnnData(X=X, obs=grp_obs.copy(), var=var)
    adata.obs_names = [str(g) for g in group_pred_df.index]
    _attach_imputed_expression_metadata(adata, X, expression_scale=expression_scale,
                                        log_base=log_base, log_pseudocount=log_pseudocount)
    adata.uns["pseudobulk_method"] = "pseudobulk"
    adata.uns["pseudobulk_unit"] = "sample_x_cellstate"
    adata.uns["modality"] = modality_id
    adata.uns["feature_label"] = feature_type
    if "lineage_order" in getattr(query_adata, "uns", {}):
        adata.uns["lineage_order"] = list(query_adata.uns["lineage_order"])
    return adata


def _build_imputed_grn_adata(query_adata, reference_entry, cluster_obs_col=None,
                             *, edge_output_path=None, compression='lzf'):
    """Returns (tf_activity_adata, edges_pseudobulk_adata, tf_pseudobulk_adata, summary).
    TF activity (per-cell summed predicted outgoing activity) drives the viewer/exploration; per (sample x cell-state) pseudobulk
    edge scores drive a correct edge differential (samples as replicates) and the GRN edge
    explorer."""
    cfg = _reference_impute_config(reference_entry, "grn")
    bundle_path = cfg.get("bundle_path")
    bundle = load_rna2grn_bundle(bundle_path) if bundle_path else load_rna2grn_bundle()
    # Build the pseudobulk the way THIS bundle was trained, not one fixed way. The
    # leukemia bundle declares nothing -> "sum_counts" -> layers['counts'] summed then
    # CP10k+log1p (unchanged behaviour). The lung bundle declares
    # "mean_over_cells_of_log1p_cp10k" -> average query_adata.X, which cellHarmony_lite
    # already normalized to CP10k+log1p per cell, so the input matches training exactly.
    pb_stat = str(cfg.get("pseudobulk_statistic")
                  or getattr(bundle, "pseudobulk_statistic", "sum_counts"))
    if pb_stat == "mean_over_cells_of_log1p_cp10k":
        layer = None
    else:
        layer = "counts" if "counts" in getattr(query_adata, "layers", {}) else None
    key = _pseudobulk_group_key(query_adata.obs, cluster_obs_col)
    added = "_pb_group" not in query_adata.obs.columns
    query_adata.obs["_pb_group"] = key.values
    try:
        gres = bundle.predict_from_adata(query_adata, groupby="_pb_group", layer=layer,
                                         pseudobulk_statistic=pb_stat)
    finally:
        if added and "_pb_group" in query_adata.obs.columns:
            del query_adata.obs["_pb_group"]
    edges = gres.predictions                                  # pseudobulk x edges (TF|Gene)
    # Predict bounded chunks. The per-cell EDGE scores are kept, not discarded: a reader
    # who selects "cells" must get a cell-level edge differential, and the pseudobulk
    # matrix below cannot give one. Each cell keeps its own predicted value; nothing is
    # broadcast from a population.
    blocks = []
    edge_blocks = []
    writer = None
    if edge_output_path is not None:
        from .disk_predictions import PredictionWriter
        template, _ = _finalize_imputed_adata(
            query_adata[:0], edges.iloc[:0], modality_id='grn', feature_label='edge',
            feature_type='GRN-edge', expression_scale='linear', log_base=None,
            base_summary=dict(gres.summary))
        writer = PredictionWriter(edge_output_path, query_adata.obs, template.var,
                                  dict(template.uns),
                                  {key: np.asarray(query_adata.obsm[key]) for key in ('X_umap',)
                                   if key in query_adata.obsm}, compression=compression)
    chunk_size = max(1, int(cfg.get("tf_activity_chunk_size", 256)))
    try:
        for start in range(0, query_adata.n_obs, chunk_size):
            prediction = bundle.predict_from_adata(
                query_adata[start:start + chunk_size], groupby=None, layer=layer,
                pseudobulk_statistic=pb_stat)
            edge_frame = prediction.predictions.astype(np.float32)
            if writer is None:
                edge_blocks.append(edge_frame)
            else:
                if not edge_frame.columns.equals(edges.columns):
                    raise ValueError('GRN prediction feature order changed between blocks')
                writer.append(edge_frame.to_numpy())
            blocks.append(bundle.tf_activity(prediction.predictions, aggregation="sum").astype(np.float32))
        if writer is not None:
            writer.close()
    except BaseException:
        if writer is not None:
            writer.abort()
        raise
    tf_df = pd.concat(blocks).reindex(query_adata.obs_names)
    edges_per_cell = pd.concat(edge_blocks).reindex(query_adata.obs_names) if writer is None else None
    del edge_blocks
    tf_adata, summary = _finalize_imputed_adata(
        query_adata, tf_df, modality_id="grn_tf", feature_label="factor", feature_type="GRN-TF",
        expression_scale="linear", log_base=None, base_summary=dict(gres.summary))
    edges_adata = None
    if edges_per_cell is not None:
        edges_adata, _ = _finalize_imputed_adata(
            query_adata, edges_per_cell, modality_id="grn", feature_label="edge",
            feature_type="GRN-edge", expression_scale="linear", log_base=None,
            base_summary=dict(gres.summary))
    del edges_per_cell
    edges_pseudobulk = _build_pseudobulk_differential_adata(
        query_adata, edges, cluster_obs_col, feature_type="GRN-edge", modality_id="grn")
    tf_pseudobulk = _build_pseudobulk_differential_adata(
        query_adata, bundle.tf_activity(edges, aggregation="sum"), cluster_obs_col,
        feature_type="GRN-TF", modality_id="grn_tf")
    for matrix in (tf_adata, tf_pseudobulk, edges_pseudobulk):
        matrix.uns["activity_statistic"] = "sum of predicted outgoing edge activity"
    summary["n_edges"] = int(edges.shape[1])
    summary["n_tfs"] = int(tf_df.shape[1])
    summary["n_pseudobulks"] = int(edges.shape[0])
    summary["pseudobulk_statistic"] = pb_stat
    for meta_key in ("reference", "tissue"):
        value = (getattr(bundle, "metadata", {}) or {}).get(meta_key)
        if value:
            summary[f"grn_{meta_key}"] = str(value)
    edges_pseudobulk.uns["prediction_summary"] = dict(summary)
    tf_pseudobulk.uns["prediction_summary"] = dict(summary)
    return tf_adata, edges_adata, edges_pseudobulk, tf_pseudobulk, summary


def _marker_output_options(meta):
    """Optional static exports; keep the compact cache for web heatmaps/PDF on demand.

    scALABLE defaults to skipping the static PDF/SVG render. The compact cache stays on,
    so interactive heatmaps and on-demand Download PDF are unaffected; only the packaged
    static files change. The `marker_heatmap_h5ad` API and CLI keep their own defaults.
    """
    qc = meta.get("qc") or {}
    return {
        "render_heatmap": qc.get("marker_render_heatmap", False),
        "write_svg": qc.get("marker_write_svg", True),
        "heatmap_dpi": qc.get("marker_heatmap_dpi"),
        "cells_per_cluster": qc.get("marker_cells_per_cluster", 100),
        "write_heatmap_tsv": False,
        "write_expression_tsv": False,
        "write_heatmap_cache": True,
    }


def _run_fastcomm_analysis(job_id, store, query_adata, combined_h5ad_path, outputs_dir, query_cluster_key, meta):
    """Run the standard scores; an optional split failure must not hide global results."""
    artifacts = {}
    fastcomm_analysis: Dict[str, object] = {"enabled": False}
    try:
        store.update_job(job_id, progress=90, message="cellHarmony step 9 of 10: cell communication inference.")
        store.append_log(job_id, "Running fastComm receptor-ligand communication analysis.")
        fastcomm_dir = outputs_dir / "fastComm"
        fastcomm_dir.mkdir(parents=True, exist_ok=True)
        fastcomm_scores_path = fastcomm_dir / "fastcomm_scores.tsv"
        fastcomm_pairs_path = fastcomm_dir / "state_pair_summary.tsv"
        fastcomm_state_expression_path = fastcomm_dir / "state_expression.tsv"
        fastcomm_species = str(meta.get("species", "")).strip().lower() or None
        store.append_log(job_id, f"[params] fastcomm state_key={query_cluster_key} species={fastcomm_species} "
                         "lr_sources=CellChatDB response_matrix=None min_cells=5 "
                         "min_lr_expression_score=0.2 max_lr_candidates_per_state_pair=5 "
                         "include_self_edges=False exemplar_min_score=0.25 exemplar_top_n=100000")
        fastcomm_result = run_fastcomm(
            FastCommParams(
                adata=query_adata,
                gene_symbol_col="gene_symbols" if "gene_symbols" in query_adata.var.columns else None,
                output=fastcomm_scores_path,
                response_matrix=None,
                lr_sources=("CellChatDB",),
                state_pair_output=fastcomm_pairs_path,
                state_expression_output=fastcomm_state_expression_path,
                state_key=query_cluster_key,
                species=fastcomm_species if fastcomm_species in {"human", "mouse"} else None,
                min_cells=5,
                min_lr_expression_score=0.2,
                max_lr_candidates_per_state_pair=5,
                include_self_edges=False,
            )
        )
        fastcomm_significant_path = fastcomm_dir / "significant_interactions.tsv"
        fastcomm_significant_md_path = fastcomm_dir / "significant_interactions.md"
        write_exemplar_report(
            ExemplarReportParams(
                scores=fastcomm_scores_path,
                output_tsv=fastcomm_significant_path,
                output_md=fastcomm_significant_md_path,
                top_n=100000,
                min_score=0.25,
                one_per_state_pair=False,
                title="Cell communication significant interactions",
            )
        )
        fastcomm_sample_key = next(
            (candidate for candidate in ("scalable_upload", "Library", "group", "sample", "Donor") if candidate in query_adata.obs.columns),
            None,
        )
        fastcomm_split_summary: Dict[str, object] = {}
        if fastcomm_sample_key:
            fastcomm_split_dir = fastcomm_dir / "per_sample"
            try:
                fastcomm_split_summary = run_fastcomm_benchmark(
                    FastCommBenchmarkParams(
                        h5ad=combined_h5ad_path,
                        gene_symbol_col="gene_symbols" if "gene_symbols" in query_adata.var.columns else None,
                        output_dir=fastcomm_split_dir,
                        state_key=query_cluster_key,
                        split_key=fastcomm_sample_key,
                        response_matrix=None,
                        lr_sources=["CellChatDB"],
                        species=fastcomm_species if fastcomm_species in {"human", "mouse"} else None,
                        min_cells=5,
                        min_lr_expression_score=0.2,
                        max_lr_candidates_per_state_pair=5,
                        include_self_edges=False,
                    )
                )
            except Exception as exc:
                fastcomm_split_summary = {"status": "failed", "message": f"{type(exc).__name__}: {exc}"}
                store.append_log(job_id, "fastComm per-sample scoring failed; global communication scores remain available: " + fastcomm_split_summary["message"])
        fastcomm_archive_path = outputs_dir / "cell_communication_fastcomm.zip"
        _write_selected_zip(fastcomm_dir, fastcomm_archive_path, suffixes=(".tsv", ".json", ".md"))
        artifacts["fastcomm_scores"] = fastcomm_scores_path
        artifacts["fastcomm_state_pairs"] = fastcomm_pairs_path
        artifacts["fastcomm_state_expression"] = fastcomm_state_expression_path
        artifacts["fastcomm_significant_interactions"] = fastcomm_significant_path
        artifacts["fastcomm_significant_report"] = fastcomm_significant_md_path
        artifacts["fastcomm_archive"] = fastcomm_archive_path
        fastcomm_analysis = {
            "enabled": True,
            "status": "completed",
            "state_key": query_cluster_key,
            "sample_key": fastcomm_sample_key,
            "populations": [str(value) for value in fastcomm_result.state_sizes.index.tolist()],
            "scores_tsv": str(fastcomm_scores_path),
            "state_pair_tsv": str(fastcomm_pairs_path),
            "state_expression_tsv": str(fastcomm_state_expression_path),
            "significant_tsv": str(fastcomm_significant_path),
            "significant_md": str(fastcomm_significant_md_path),
            "significance_threshold": 0.25,
            "archive": str(fastcomm_archive_path),
            "per_sample": fastcomm_split_summary,
            "summary": fastcomm_result.summary,
        }
        store.append_log(
            job_id,
            (
                "fastComm analysis complete: "
                f"states={fastcomm_result.summary.get('n_states')} "
                f"edges={fastcomm_result.summary.get('n_scored_edges')} "
                f"genes={fastcomm_result.summary.get('n_loaded_genes')}"
            ),
        )
    except Exception as exc:
        fastcomm_analysis = {
            "enabled": False,
            "status": "failed",
            "message": f"{type(exc).__name__}: {exc}" if str(exc) else type(exc).__name__,
            "state_key": query_cluster_key,
        }
        store.append_log(job_id, f"fastComm analysis skipped: {fastcomm_analysis['message']}")

    return fastcomm_analysis, artifacts


def _emit_modality_marker_heatmap(modality_id, modality_adata, outputs_dir, query_cluster_key, meta):
    """Per-state markers on the original prediction scale; empty results are optional."""
    file_label = "lipid" if modality_id == "lipids" else modality_id
    mdir = outputs_dir / f"marker_heatmap_{modality_id}"
    mdir.mkdir(parents=True, exist_ok=True)
    try:
        outs = marker_mod.generate_marker_heatmap_from_adata(
            modality_adata,
            cluster_key=query_cluster_key,
            out=str(mdir / f"cell_state_{file_label}_marker_heatmap.pdf"),
            top_n=5, marker_method="markerfinder", seed=0,
            # Imputed modalities are continuous predictions, not RNA counts. They
            # already derive from the model's normalized input; enforcing RNA library
            # totals on them rejects valid scores or changes their biological meaning.
            validate_scaling=False,
            centroid_method="mean",
            export_networks=False, network_top_n=0, network_jobs=1,
            species=meta.get("species"), **_marker_output_options(meta),
        )
    except marker_mod.NoMarkersSelectedError:
        return {"enabled": False, "modality": modality_id, "cluster_key": query_cluster_key,
                "message": "No markers passed selection; expression and differential views remain available."}
    archive = outputs_dir / f"cell_state_{file_label}_markers.zip"
    _write_selected_zip(mdir, archive, suffixes=(".pdf", ".tsv", ".png", ".npz"),
                        exclude_paths=() if outs.get("pdf") else
                        (mdir / f"cell_state_{file_label}_marker_heatmap.pdf",))
    analysis = {
        "enabled": True, "cluster_key": query_cluster_key,
        "centroids_tsv": str(outs["centroids_tsv"]),
        "markers_tsv": str(outs["markers_tsv"]), "archive": str(archive),
        "networks": [], "modality": modality_id,
        "output_options": _marker_output_options(meta), "timings": outs.get("timings", {}),
    }
    if outs.get("pdf"):
        analysis["heatmap_pdf"] = str(outs["pdf"])
    if outs.get("heatmap_tsv"):
        analysis["heatmap_tsv"] = str(outs["heatmap_tsv"])
    if outs.get("heatmap_cache"):
        analysis["heatmap_cache"] = str(outs["heatmap_cache"])
    if outs.get("heatmap_column_tsv"):
        analysis["expression_tsv"] = str(outs["heatmap_column_tsv"])
    return analysis


def _modality_h5ad_path(meta: Dict, modality: str) -> Path:
    normalized = _normalize_modality_id(modality)
    if normalized == "rna":
        raw_path = str(meta.get("artifacts", {}).get("combined_h5ad", "")).strip()
    else:
        raw_path = str((_modality_artifacts(meta).get(normalized) or {}).get("h5ad", "")).strip()
    if not raw_path:
        raise FileNotFoundError(f"No AnnData artifact is available for modality '{normalized}'.")
    path = Path(raw_path)
    if not path.exists():
        raise FileNotFoundError(f"No AnnData artifact is available for modality '{normalized}'.")
    return path


def _modality_differential_h5ad_path(meta: Dict, modality: str,
                                     comparison_type: str = "") -> Path:
    """The matrix a differential reads, chosen by what the reader selected.

    A modality can register two matrices: one row per cell, and one row per
    (sample x cell-state) pseudobulk. GRN edges used to register the pseudobulk under
    both keys, so a "cells" comparison silently tested pseudobulks and every cell state
    failed the minimum. `pseudobulk_h5ad` now carries the aggregate, and it is used only
    when the reader asked for a pseudobulk comparison.
    """
    normalized = _normalize_modality_id(modality)
    entry = _modality_artifacts(meta).get(normalized) or {}
    if entry.get("legacy_enrichment"):
        raise ValueError("This legacy job has TF enrichment only. Reprocess the upload with GRN imputation to compute predicted TF activity differentials.")
    if comparison_type == "pseudobulk":
        pseudobulk = str(entry.get("pseudobulk_h5ad", "")).strip()
        if pseudobulk and Path(pseudobulk).exists():
            return Path(pseudobulk)
    if comparison_type == "cells":
        # Older lipid/metabolite jobs stored a pseudobulk under differential_h5ad.
        # The cell-level selection must read the per-cell modality output.
        return _modality_h5ad_path(meta, modality)
    diff = str(entry.get("differential_h5ad", "")).strip()
    if diff and Path(diff).exists():
        return Path(diff)
    return _modality_h5ad_path(meta, modality)


def _differential_runtime_params(modality: str, comparison_type: str) -> Dict[str, object]:
    normalized = _normalize_modality_id(modality)
    # These branches used to ignore `comparison_type` and always return pseudobulk
    # settings. A reader who selected "cells" then got a test over (sample x cell-state)
    # pseudobulks, one value per state per group, and every cell state failed the
    # minimum. The selection now decides, for every modality.
    if normalized in {"grn", "grn_tf"}:
        if comparison_type == "pseudobulk":
            # Samples as replicates: 2 pseudobulks a side, raw p between matched states.
            return {
                "method": "wilcoxon",
                "alpha": 0.05,
                "fc_thresh": 1.1,
                "min_cells_per_group": 2,
                "use_rawp": True,
            }
        return {
            "method": "wilcoxon",
            "alpha": 0.05,
            "fc_thresh": 1.1,
            "min_cells_per_group": 20,
            "use_rawp": False,
        }
    if normalized in ("metabolite", "lipid"):
        if comparison_type == "pseudobulk":
            return {
                "method": "wilcoxon",
                "alpha": 0.05,
                "fc_thresh": 1.2,
                "min_cells_per_group": 2,
                "use_rawp": True,
            }
        return {
            "method": "wilcoxon",
            "alpha": 0.05,
            "fc_thresh": 1.2,
            "min_cells_per_group": 20,
            "use_rawp": False,
        }
    if normalized in ("lipids", "adt"):
        return {
            "method": "wilcoxon",
            "alpha": 0.05,
            "fc_thresh": 1.0,
            "min_cells_per_group": 10 if comparison_type == "cells" else 1,
            "use_rawp": bool(comparison_type == "pseudobulk"),
        }
    return {
        "method": "wilcoxon",
        "alpha": 0.05,
        "fc_thresh": 1.2,
        "min_cells_per_group": 1 if comparison_type == "pseudobulk" else 20,
        "use_rawp": bool(comparison_type == "pseudobulk"),
    }


def _split_uploads(files: List[Dict[str, str]], uploads_dir: Path) -> Tuple[List[Tuple[str, str]], Optional[str | List[Tuple[str, str]]]]:
    h5_files: List[Tuple[str, str]] = []
    h5ad_entries = []
    for record in files:
        path = uploads_dir / record["filename"]
        sample_name = str(record.get("sample_name", "")).strip() or path.stem
        suffix = path.suffix.lower()
        if suffix == ".h5ad":
            h5ad_entries.append((str(path), sample_name))
        else:
            h5_files.append((str(path), sample_name))
    h5ad_file = None
    if h5ad_entries:
        if h5_files:
            raise ValueError("Mixing .h5ad with other file types is not supported.")
        h5ad_file = h5ad_entries[0][0] if len(h5ad_entries) == 1 else h5ad_entries
    if not h5_files and not h5ad_file:
        raise ValueError("No compatible input files detected.")
    return h5_files, h5ad_file


def _lookup_reference(species: str, reference_id: str, registry_path: Path) -> Dict:
    with registry_path.open("r", encoding="utf-8") as handle:
        registry = json.load(handle)
    for entry in registry.get("species", []):
        if entry.get("id") != species:
            continue
        for ref in entry.get("references", []):
            if ref.get("id") == reference_id:
                resolved = dict(ref)
                base_dir = registry_path.parent
                for key in (
                    "states_tsv",
                    "reference_clusters_tsv",
                    "reference_coords_tsv",
                    "reference_h5ad",
                ):
                    value = resolved.get(key)
                    if not value:
                        continue
                    path = Path(value)
                    if not path.is_absolute():
                        resolved[key] = str((base_dir / path).resolve())
                impute_config = resolved.get("impute_config")
                if isinstance(impute_config, dict):
                    normalized_config: Dict[str, Dict[str, object]] = {}
                    for modality_key, config in impute_config.items():
                        modality_id = _normalize_modality_id(modality_key, default="")
                        if not modality_id or not isinstance(config, dict):
                            continue
                        config_resolved = dict(config)
                        bundle_value = config_resolved.get("bundle_path")
                        if bundle_value:
                            bundle_path = Path(str(bundle_value))
                            if not bundle_path.is_absolute():
                                config_resolved["bundle_path"] = str((base_dir / bundle_path).resolve())
                        normalized_config[modality_id] = config_resolved
                    resolved["impute_config"] = normalized_config
                return resolved
    raise ValueError(f"Reference '{reference_id}' for species '{species}' not found in registry.")


def _ensure_reference_fields(reference_entry: Dict) -> None:
    required = ["states_tsv", "reference_clusters_tsv", "reference_coords_tsv"]
    missing = [key for key in required if key not in reference_entry]
    if missing:
        raise ValueError(f"Reference metadata missing required keys: {', '.join(missing)}")


def _first_reference_gene(states_tsv: str) -> Optional[str]:
    try:
        reference_df = pd.read_csv(states_tsv, sep="\t", index_col=0, nrows=1)
    except Exception:
        return None
    if reference_df.empty:
        return None
    return str(reference_df.index[0])


def _job_sample_names(meta: Dict) -> List[str]:
    sample_names: List[str] = []
    for record in meta.get("files", []):
        sample_name = str(record.get("sample_name", "")).strip()
        if sample_name:
            sample_names.append(sample_name)
    return sample_names


def _sample_name_aliases(meta: Dict) -> Dict[str, List[str]]:
    aliases: Dict[str, List[str]] = {}
    for record in meta.get("files", []):
        sample_name = str(record.get("sample_name", "")).strip()
        filename = str(record.get("filename", "")).strip()
        if not sample_name or not filename:
            continue
        path = Path(filename)
        candidates = [sample_name, path.stem]
        if path.suffix.lower() == ".h5":
            candidates.append(path.name.replace(".h5", ""))
        elif path.suffix.lower() == ".h5ad":
            candidates.append(path.name.replace(".h5ad", ""))
        match = re.match(r"(.+)_\d+$", path.stem)
        if match:
            candidates.append(match.group(1))
        deduped = []
        seen = set()
        for candidate in candidates:
            candidate = str(candidate).strip()
            if candidate and candidate not in seen:
                deduped.append(candidate)
                seen.add(candidate)
        aliases[sample_name] = deduped
    return aliases


def _resolve_samples_for_adata(
    adata: ad.AnnData,
    meta: Dict,
    selected_samples: List[str],
) -> Tuple[str, Dict[str, str]]:
    candidate_columns = [column for column in ("scalable_upload", "Library", "group", "sample") if column in adata.obs.columns]
    if not candidate_columns:
        raise ValueError("Aligned AnnData is missing the sample metadata required for group comparison.")

    aliases = _sample_name_aliases(meta)
    selected_order = [str(sample).strip() for sample in selected_samples if str(sample).strip()]
    best_column = None
    best_resolved: Dict[str, str] = {}
    best_score = -1

    for column in candidate_columns:
        available = set(adata.obs[column].astype(str))
        resolved: Dict[str, str] = {}
        score = 0
        for sample in selected_order:
            candidates = aliases.get(sample, [])
            if sample not in candidates:
                candidates = [sample] + candidates
            match = next((candidate for candidate in candidates if candidate in available), None)
            if match is not None:
                resolved[sample] = match
                score += 1
        if score > best_score:
            best_column = column
            best_resolved = resolved
            best_score = score
        if score == len(selected_order):
            return column, resolved

    missing = [sample for sample in selected_order if sample not in best_resolved]
    details = []
    if best_column is not None:
        values = sorted(set(adata.obs[best_column].astype(str)))
        preview = ", ".join(values[:10])
        suffix = ", …" if len(values) > 10 else ""
        details.append(f"best matching column '{best_column}' contains: {preview}{suffix}")
    if candidate_columns:
        details.append(f"available sample columns: {', '.join(candidate_columns)}")
    extra = f" ({'; '.join(details)})" if details else ""
    raise ValueError(f"Selected samples were not found in the aligned AnnData: {', '.join(missing)}{extra}")


def _read_h5ad_obs(h5ad_path):
    """Read annotations alone; backed AnnData still imports layers and obsm."""
    import h5py
    from altanalyze3.components.anndata_compat import read_elem
    with h5py.File(h5ad_path, "r") as fh:
        return read_elem(fh["obs"])


def _candidate_population_columns(h5ad_path: Path, preferred: Optional[List[str]] = None) -> List[Dict[str, object]]:
    if not h5ad_path.exists():
        return []

    obs = _read_h5ad_obs(h5ad_path)
    n_obs = max(len(obs), 1)

    max_categories = max(8, min(200, n_obs // 2 if n_obs > 1 else 2))
    excluded_columns = {
        "sample",
        "group",
        "Library",
        "pct_counts_mt",
        "UMAP-X",
        "UMAP-Y",
        "UMAP_leiden_X",
        "UMAP_leiden_Y",
    }

    options: List[Dict[str, object]] = []
    for column in obs.columns:
        if column in excluded_columns:
            continue
        series = obs[column]
        if pd.api.types.is_numeric_dtype(series) and not pd.api.types.is_bool_dtype(series):
            continue
        non_null = series[series.notna()].astype(str).str.strip()
        non_null = non_null[non_null != ""]
        unique_values = pd.Index(non_null).unique().tolist()
        n_unique = len(unique_values)
        if n_unique < 2 or n_unique > max_categories:
            continue
        options.append(
            {
                "value": str(column),
                "label": str(column),
                "n_categories": n_unique,
            }
        )

    preferred_order = {value: idx for idx, value in enumerate(preferred or [])}
    options.sort(key=lambda item: (0 if item["value"] in preferred_order else 1, preferred_order.get(item["value"], 999), item["label"]))
    return options


def _candidate_group_fields(
    h5ad_path: Path,
    preferred: Optional[List[str]] = None,
    max_categories: Optional[int] = 120,
) -> Tuple[List[Dict[str, object]], Dict[str, List[str]]]:
    if not h5ad_path.exists():
        return [], {}

    obs = _read_h5ad_obs(h5ad_path)

    excluded_columns = {
        "pct_counts_mt",
        "UMAP-X",
        "UMAP-Y",
        "UMAP_leiden_X",
        "UMAP_leiden_Y",
    }

    options: List[Dict[str, object]] = []
    values_by_field: Dict[str, List[str]] = {}
    for column in obs.columns:
        column_text = str(column).strip()
        if not column_text or column_text in excluded_columns or "umap" in column_text.lower():
            continue
        series = obs[column]
        if pd.api.types.is_numeric_dtype(series) and not pd.api.types.is_bool_dtype(series):
            continue
        values = series.astype(str).str.strip().replace({"nan": "", "None": ""})
        unique_values = [value for value in pd.Index(values[values != ""]).unique().tolist() if value]
        if len(unique_values) < 2:
            continue
        if max_categories is not None and len(unique_values) > max_categories:
            continue
        values_by_field[column_text] = unique_values
        options.append(
            {
                "value": column_text,
                "label": column_text,
                "n_categories": len(unique_values),
            }
        )

    preferred_order = {value: idx for idx, value in enumerate(preferred or [])}
    options.sort(key=lambda item: (0 if item["value"] in preferred_order else 1, preferred_order.get(item["value"], 999), item["label"]))
    return options, values_by_field


def _upload_profile(meta: Dict) -> Dict[str, object]:
    files = meta.get("files") or []
    extensions: List[str] = []
    for record in files:
        filename = str((record or {}).get("filename") or "").strip().lower()
        if "." not in filename:
            continue
        extensions.append(filename.rsplit(".", 1)[1])

    total_files = len(extensions)
    h5_count = sum(1 for ext in extensions if ext == "h5")
    h5ad_count = sum(1 for ext in extensions if ext == "h5ad")
    single_h5 = total_files == 1 and h5_count == 1
    single_h5ad = total_files == 1 and h5ad_count == 1
    multiple_h5 = total_files >= 2 and h5_count == total_files
    multiple_h5ad = total_files >= 2 and h5ad_count == total_files

    return {
        "total_files": total_files,
        "extensions": extensions,
        "single_h5": single_h5,
        "single_h5ad": single_h5ad,
        "multiple_h5": multiple_h5,
        "multiple_h5ad": multiple_h5ad,
        "differential_eligible": bool(single_h5ad or multiple_h5 or multiple_h5ad),
        "allow_alternate_population_fields": bool(single_h5ad or multiple_h5ad),
        "show_secondary_display_filter": not single_h5,
    }


def _default_differential_state(
    enabled: bool,
    default_population_col: Optional[str],
    default_sample_field: Optional[str],
    default_modality: str = "rna",
) -> Dict[str, object]:
    if enabled:
        message = "Select a cell-state field and numerator/denominator sample groups to run cellHarmony-differential."
    else:
        message = "Differential gene analyses between biological groups (i.e., disease versus controls) are only enabled when two or more samples (multiple h5 files or a single h5ad) are uploaded for the job."
    return {
        "status": "idle",
        "progress": 0,
        "message": message,
        "config": {},
        "artifacts": {},
        "networks": [],
        "go_terms_included": False,
        "default_population_col": default_population_col,
        "default_sample_field": default_sample_field,
        "default_modality": _normalize_modality_id(default_modality),
    }


def _update_differential_state(store: JobStore, job_id: str, **changes) -> Dict[str, object]:
    meta = store.get_job(job_id)
    current = dict(meta.get("differential") or {})
    current.update(changes)
    store.update_job(job_id, differential=current)
    return current


def _differential_de_progress(store, job_id, modality):
    """Persist real native-DE stages so polling does not stay at 35%."""
    import time
    feature = "GRN edges" if modality == "grn" else str(_modality_definition(modality).get("label", modality))
    previous = [None, 0.0]

    def report(*, phase, label, completed, total):
        fraction = completed / max(1, total)
        if phase == "population":
            progress = 35 + int(17 * fraction)
            detail = f"testing cell state {completed + 1} of {total}: {label}"
        elif phase == "pooled":
            progress, detail = 53, "testing the pooled comparison"
        elif phase == "patterns":
            progress, detail = 54, "identifying cross-state patterns"
        elif phase == "coreg":
            progress, detail = 55 + int(fraction), f"testing co-regulated pattern {completed + 1} of {total}"
        elif phase == "assignment":
            progress, detail = 57 + int(2 * fraction), f"classifying differential features ({completed:,} of {total:,})"
        else:
            progress, detail = 59, "assembling differential results"
        identity = (phase, label)
        now = time.monotonic()
        if identity == previous[0] and now - previous[1] < 1.0:
            return
        previous[:] = [identity, now]
        message = f"Differential {feature}: {detail}."
        _update_differential_state(store, job_id, message=message, progress=progress)
        store.append_log(job_id, "[differential progress] " + message)

    return report


def _group_display_label(samples: List[str]) -> str:
    ordered = [str(sample).strip() for sample in samples if str(sample).strip()]
    if len(ordered) <= 3:
        return " + ".join(ordered)
    head = " + ".join(ordered[:3])
    return f"{head} + {len(ordered) - 3} more"


def _comparison_tag(group1_samples: List[str], group2_samples: List[str]) -> str:
    lhs = "__".join(NetPerspective.safe_component(sample, fallback="sample") for sample in group1_samples)
    rhs = "__".join(NetPerspective.safe_component(sample, fallback="sample") for sample in group2_samples)
    tag = f"{lhs}_vs_{rhs}"
    if len(tag.encode("utf-8")) > 120:
        import hashlib
        digest = hashlib.sha256(tag.encode("utf-8")).hexdigest()[:16]
        prefix = tag.encode("utf-8")[:90].decode("utf-8", errors="ignore")
        tag = f"{prefix}_{digest}"
    return tag


def _bh_fdr(pvalues: List[float]) -> List[float]:
    if not pvalues:
        return []
    # A missing p-value stays missing. Treating it as 1.0 counted an untested feature
    # as tested and not significant, and it shifted the BH ranks of everything else.
    raw = np.asarray([float(value) for value in pvalues], dtype=float)
    finite = np.isfinite(raw)
    out = np.full(raw.shape, np.nan, dtype=float)
    if not finite.any():
        return out.tolist()
    arr = np.clip(raw[finite], 0.0, 1.0)
    order = np.argsort(arr)
    ranked = arr[order]
    adjusted = ranked * float(len(ranked)) / np.arange(1, len(ranked) + 1, dtype=float)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adj = np.empty_like(adjusted)
    adj[order] = np.clip(adjusted, 0.0, 1.0)
    out[finite] = adj
    return out.tolist()


def _fastcomm_split_scores_long_path(meta: Dict) -> Path:
    analysis = meta.get("fastcomm_analysis") or {}
    per_sample = analysis.get("per_sample") or {}
    if per_sample.get("status") == "failed":
        raise ValueError("Per-sample fastComm scoring failed: " + str(per_sample.get("message") or "see pipeline log"))
    raw_path = str(per_sample.get("split_scores_long_tsv") or "").strip()
    if not raw_path:
        output_dir = str(per_sample.get("output_dir") or "").strip()
        if output_dir:
            raw_path = str(Path(output_dir) / "split_scores_long.tsv")
    if not raw_path:
        scores_path = str(analysis.get("scores_tsv") or "").strip()
        if scores_path:
            raw_path = str(Path(scores_path).parent / "per_sample" / "split_scores_long.tsv")
    if not raw_path:
        raise ValueError("Per-sample fastComm scores are unavailable for cell-communication differential analysis.")
    path = Path(raw_path)
    if not path.exists():
        raise ValueError(f"Per-sample fastComm scores were not found: {path}")
    return path


def _resolve_fastcomm_group_splits(
    meta: Dict,
    *,
    sample_field: str,
    sample_key: str,
    group_values: List[str],
) -> List[str]:
    selected_values = [str(value).strip() for value in group_values if str(value).strip()]
    if not selected_values:
        return []
    if sample_field == sample_key or not sample_field:
        return list(dict.fromkeys(selected_values))

    combined_h5ad_path = Path(str(meta.get("artifacts", {}).get("combined_h5ad", "")).strip())
    if not combined_h5ad_path.exists():
        raise ValueError("Combined AnnData is unavailable for resolving cell-communication comparison groups.")

    adata = ad.read_h5ad(combined_h5ad_path, backed="r")
    try:
        if sample_field not in adata.obs.columns:
            raise ValueError(f"Selected group field obs['{sample_field}'] is not present in the aligned AnnData.")
        if sample_key not in adata.obs.columns:
            raise ValueError(f"Cell-communication scoring key obs['{sample_key}'] is not present in the aligned AnnData.")
        group_series = adata.obs[sample_field].astype(str).str.strip()
        split_series = adata.obs[sample_key].astype(str).str.strip()
        resolved: List[str] = []
        missing: List[str] = []
        for group_value in selected_values:
            mask = group_series == group_value
            if int(np.asarray(mask).sum()) == 0:
                missing.append(group_value)
                continue
            splits = [value for value in pd.Index(split_series.loc[mask]).unique().tolist() if str(value).strip()]
            if not splits:
                missing.append(group_value)
                continue
            resolved.extend(str(value).strip() for value in splits if str(value).strip())
    finally:
        _close_backed_adata(adata)

    if missing:
        raise ValueError(
            f"Selected group values were not found in obs['{sample_field}'] with usable obs['{sample_key}'] mappings: "
            + ", ".join(missing)
        )
    return list(dict.fromkeys(resolved))


def _write_zip_archive(source_dir: Path, archive_path: Path) -> Path:
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED) as handle:
        for file_path in sorted(source_dir.rglob("*")):
            if not file_path.is_file():
                continue
            if file_path.suffix.lower() == ".h5ad":
                continue
            if "_goelite_downloads" in file_path.parts:
                continue
            handle.write(file_path, arcname=str(file_path.relative_to(source_dir)))
    return archive_path


def _append_umap_to_assignments(assignments_path: Path, coordinates_path: Path) -> Path:
    assignments = pd.read_csv(assignments_path, sep="\t")
    if assignments.empty:
        assignments["UMAP1"] = []
        assignments["UMAP2"] = []
        assignments.to_csv(assignments_path, sep="\t", index=False)
        return assignments_path

    barcode_column = str(assignments.columns[0])
    coords = pd.read_csv(coordinates_path, sep="\t")
    if coords.empty:
        assignments["UMAP1"] = np.nan
        assignments["UMAP2"] = np.nan
        assignments.to_csv(assignments_path, sep="\t", index=False)
        return assignments_path

    coords_barcode_column = str(coords.columns[0])
    rename_map = {coords_barcode_column: barcode_column}
    if "umap_0" in coords.columns:
        rename_map["umap_0"] = "UMAP1"
    if "umap_1" in coords.columns:
        rename_map["umap_1"] = "UMAP2"
    coords = coords.rename(columns=rename_map)
    required = [barcode_column, "UMAP1", "UMAP2"]
    missing = [column for column in required if column not in coords.columns]
    if missing:
        raise ValueError(f"Approximate UMAP coordinates missing required columns: {', '.join(missing)}")
    coords = coords[required].drop_duplicates(subset=[barcode_column])
    merged = assignments.merge(coords, on=barcode_column, how="left", sort=False)
    merged.to_csv(assignments_path, sep="\t", index=False)
    return assignments_path


def _write_selected_zip(source_dir: Path, archive_path: Path, *, suffixes: tuple[str, ...],
                        exclude_paths=()) -> Path:
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    excluded = {Path(path).resolve() for path in exclude_paths}
    with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED) as handle:
        for file_path in sorted(source_dir.rglob("*")):
            if not file_path.is_file():
                continue
            if file_path.resolve() in excluded:
                continue
            if suffixes and file_path.suffix.lower() not in suffixes:
                continue
            handle.write(file_path, arcname=str(file_path.relative_to(source_dir)))
    return archive_path


CELL_COMMUNICATION_DIFF_FDR = 0.10
CELL_COMMUNICATION_DIFF_MIN_DELTA = 0.05


def cell_communication_significant(detailed: pd.DataFrame) -> pd.Series:
    """The rule the cell-communication DEG summary counts as num_DEG."""
    return ((pd.to_numeric(detailed["fdr"], errors="coerce") <= CELL_COMMUNICATION_DIFF_FDR)
            & (pd.to_numeric(detailed["abs_delta_score"], errors="coerce") >= CELL_COMMUNICATION_DIFF_MIN_DELTA))


def _run_cell_communication_differential(
    *,
    job_id: str,
    store: JobStore,
    meta: Dict,
    run_root: Path,
    deg_dir: Path,
    comparison_tag: str,
    case_label: str,
    control_label: str,
    group1_samples: List[str],
    group2_samples: List[str],
    sample_field: str,
    population_col: str,
    comparison_type: str,
) -> Dict[str, object]:
    analysis = meta.get("fastcomm_analysis") or {}
    sample_key = str(analysis.get("sample_key") or "").strip()
    if not sample_key:
        raise ValueError("Cell-communication differential analysis requires per-sample fastComm scoring.")
    resolved_group1_splits = _resolve_fastcomm_group_splits(
        meta,
        sample_field=sample_field or sample_key,
        sample_key=sample_key,
        group_values=group1_samples,
    )
    resolved_group2_splits = _resolve_fastcomm_group_splits(
        meta,
        sample_field=sample_field or sample_key,
        sample_key=sample_key,
        group_values=group2_samples,
    )
    split_overlap = sorted(set(resolved_group1_splits) & set(resolved_group2_splits))
    if split_overlap:
        raise ValueError(
            "Selected comparison groups resolve to overlapping cell-communication samples: "
            + ", ".join(split_overlap)
        )
    comparison_mode = (
        "replicate_group_contrast"
        if min(len(resolved_group1_splits), len(resolved_group2_splits)) >= 2
        else "single_sample_direct_contrast"
    )
    store.append_log(
        job_id,
        (
            "[params] cell_communication_groups "
            f"sample_field={sample_field or sample_key} sample_key={sample_key} "
            f"resolved_group1={resolved_group1_splits} resolved_group2={resolved_group2_splits} "
            f"comparison_mode={comparison_mode}"
        ),
    )

    _update_differential_state(store, job_id, message="Comparing per-sample ligand-receptor communication scores.", progress=35)
    split_path = _fastcomm_split_scores_long_path(meta)
    scores = pd.read_csv(split_path, sep="\t")
    # fastcomm_score is scaled by each sample's own top edge; a job can test lr_expression_score
    # (one log1p CP10k scale in every sample) by setting fastcomm_analysis.plot_score_column.
    score_column = str(analysis.get("plot_score_column") or "fastcomm_score").strip() or "fastcomm_score"
    required = {"split", "sender_state", "receiver_state", "ligand", "receptor", "fastcomm_score", score_column}
    missing = required.difference(scores.columns)
    if missing:
        raise ValueError(f"Per-sample fastComm scores missing required columns: {', '.join(sorted(missing))}")
    if scores.empty:
        raise ValueError("Per-sample fastComm score table is empty.")

    scores = scores.copy()
    scores["split"] = scores["split"].astype(str)
    wanted_splits = list(dict.fromkeys(resolved_group1_splits + resolved_group2_splits))
    missing_splits = sorted(set(wanted_splits) - set(scores["split"].astype(str)))
    if missing_splits:
        raise ValueError("Selected groups include sample values without per-sample fastComm scores: " + ", ".join(missing_splits))

    key_cols = ["sender_state", "receiver_state", "ligand", "receptor"]
    for column in key_cols:
        scores[column] = scores[column].astype(str)
    scores[score_column] = pd.to_numeric(scores[score_column], errors="coerce").fillna(0.0)
    scores["interaction_id"] = scores[key_cols].agg("|".join, axis=1)
    score_matrix = scores.pivot_table(index="interaction_id", columns="split", values=score_column, aggfunc="max", fill_value=0.0)
    for split in wanted_splits:
        if split not in score_matrix.columns:
            score_matrix[split] = 0.0

    annotation = scores.sort_values(score_column, ascending=False).drop_duplicates("interaction_id", keep="first").set_index("interaction_id")
    rows: List[Dict[str, object]] = []
    pvalues: List[float] = []
    for interaction_id, values in score_matrix.iterrows():
        case_values = pd.to_numeric(values[resolved_group1_splits], errors="coerce").fillna(0.0).astype(float).to_numpy()
        control_values = pd.to_numeric(values[resolved_group2_splits], errors="coerce").fillna(0.0).astype(float).to_numpy()
        case_mean = float(np.mean(case_values)) if case_values.size else 0.0
        control_mean = float(np.mean(control_values)) if control_values.size else 0.0
        delta = case_mean - control_mean
        if comparison_mode == "replicate_group_contrast" and np.unique(np.concatenate([case_values, control_values])).size > 1:
            try:
                pval = float(stats.mannwhitneyu(case_values, control_values, alternative="two-sided").pvalue)
            except Exception:
                pval = float("nan")
        else:
            # No test was run: either this group pair has fewer than 2 samples a side, or
            # every value is identical. A placeholder of 1.0 reads as "tested and not
            # significant", which is a different claim from "not tested".
            pval = float("nan")
        pvalues.append(pval)
        ann = annotation.loc[interaction_id]
        sender = str(ann["sender_state"])
        receiver = str(ann["receiver_state"])
        ligand = str(ann["ligand"])
        receptor = str(ann["receptor"])
        response_score = pd.to_numeric(pd.Series([ann.get("receiver_response_score", np.nan)]), errors="coerce").iloc[0]
        lr_score = pd.to_numeric(pd.Series([ann.get("lr_expression_score_scaled", np.nan)]), errors="coerce").iloc[0]
        rows.append(
            {
                "population": receiver,
                "sender_state": sender,
                "receiver_state": receiver,
                "ligand": ligand,
                "receptor": receptor,
                "gene": f"{sender}->{receiver}:{ligand}->{receptor}",
                "interaction": f"{ligand}->{receptor}",
                "case_label": case_label,
                "control_label": control_label,
                "case_mean_score": case_mean,
                "control_mean_score": control_mean,
                "delta_score": delta,
                "log2fc": float(np.log2((case_mean + 1e-4) / (control_mean + 1e-4))),
                "pval": pval,
                "comparison_mode": comparison_mode,
                "n_case": int(case_values.size),
                "n_control": int(control_values.size),
                "max_sample_score": float(np.max(np.concatenate([case_values, control_values]))) if case_values.size or control_values.size else 0.0,
                "receiver_response_score": float(response_score) if np.isfinite(response_score) else np.nan,
                "lr_expression_score": float(lr_score) if np.isfinite(lr_score) else np.nan,
                "response_support_genes": str(ann.get("response_support_genes", "") or ""),
            }
        )

    detailed = pd.DataFrame(rows)
    detailed["abs_delta_score"] = detailed["delta_score"].abs()
    # With one sample a side nothing is tested. The interactions are still ranked by
    # effect, but that ranking goes in its own column: writing it into `pval` made a
    # normalised rank look like a probability, and feeding it to Benjamini-Hochberg
    # produced an `fdr` that carried no error rate at all.
    tested = comparison_mode == "replicate_group_contrast"
    detailed["effect_rank"] = (
        detailed["abs_delta_score"].rank(method="first", ascending=False)
        / max(float(detailed.shape[0]), 1.0)
    )
    detailed["test_applied"] = bool(tested)
    detailed["no_test_reason"] = (
        "" if tested else
        "fewer than 2 cell-communication samples in a group, so no test was run; "
        "rank by effect_rank and delta_score")
    if tested:
        detailed["fdr"] = _bh_fdr(pd.to_numeric(detailed["pval"], errors="coerce").tolist())
        detailed = detailed.sort_values(
            ["fdr", "abs_delta_score", "max_sample_score"],
            ascending=[True, False, False]).reset_index(drop=True)
    else:
        detailed["pval"] = np.nan
        detailed["fdr"] = np.nan
        detailed = detailed.sort_values(
            ["abs_delta_score", "max_sample_score"],
            ascending=[False, False]).reset_index(drop=True)

    comparison_path = deg_dir / f"cell_communication_comparison_{comparison_tag}.tsv"
    detail_path = deg_dir / f"DEG_detailed_cell_communication_{comparison_tag}.tsv"
    summary_path = deg_dir / f"DEG_summary_cell_communication_{comparison_tag}.tsv"
    from altanalyze3.components.fastComm.differential_report import write_report
    report_config = (meta.get("differential") or {}).get("config") or {}
    metric = report_config.get("report_metric", "adjp")
    alpha = float(report_config.get("report_alpha", CELL_COMMUNICATION_DIFF_FDR))
    report_path = deg_dir / f"fastComm_{comparison_tag}.xlsx"
    write_report(report_path, {"Predictions": detailed.rename(columns={
        "sender_state": "sender", "receiver_state": "receiver",
        "pval": "raw_p", "fdr": "native_q",
    })}, metric=metric, alpha=alpha, context=(
        "Per-sample fastComm differential results. Only the selected P threshold applies."
        if tested else "No replicate group test available. No inferential predictions."))
    detailed.to_csv(comparison_path, sep="\t", index=False)
    detailed.to_csv(detail_path, sep="\t", index=False)
    summary = (
        detailed.assign(significant=cell_communication_significant(detailed))
        .groupby("population", as_index=False)
        .agg(num_DEG=("significant", "sum"), tested_genes=("gene", "count"), max_abs_delta_score=("abs_delta_score", "max"))
    )
    summary.to_csv(summary_path, sep="\t", index=False)

    manifest = {
        "run_id": run_root.name,
        "modality": "cell_communication",
        "feature_label": "ligand-receptor interaction",
        "population_col": population_col,
        "sample_field": sample_field or sample_key,
        "sample_key": sample_key,
        "case_label": case_label,
        "control_label": control_label,
        "group1_samples": group1_samples,
        "group2_samples": group2_samples,
        "resolved_group1_splits": resolved_group1_splits,
        "resolved_group2_splits": resolved_group2_splits,
        "comparison_type": comparison_type,
        "comparison_mode": comparison_mode,
        "score": (
            "direct delta of single-sample fastComm scores; pval/fdr are empirical effect-rank priorities, not replicate-based inference"
            if comparison_mode == "single_sample_direct_contrast"
            else "delta of per-sample fastComm score; positive values are higher in the numerator group"
        ),
        "score_column": score_column,
        "n_interactions": int(detailed.shape[0]),
    }
    write_run_provenance(run_root, meta.get("model_versions", {}), application="scALABLE-differential")
    manifest["model_version_ids"] = {key: record["model_version_id"]
                                     for key, record in meta.get("model_versions", {}).items()}
    manifest_path = run_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")
    archive_path = run_root.parent / f"{run_root.name}.zip"
    _write_zip_archive(run_root, archive_path)

    artifacts: Dict[str, Path] = {
        "archive": archive_path,
        "manifest": manifest_path,
        "cell_communication_comparison": comparison_path,
        "fastcomm_predictions": report_path,
        detail_path.stem: detail_path,
        summary_path.stem: summary_path,
    }
    _update_differential_state(
        store,
        job_id,
        run_id=run_root.name,
        comparison_tag=comparison_tag,
        case_label=case_label,
        control_label=control_label,
        config={
            "modality": "cell_communication",
            "population_col": population_col,
            "sample_field": sample_field or sample_key,
            "group1_samples": group1_samples,
            "group2_samples": group2_samples,
            "comparison_type": comparison_type,
        },
        artifacts={key: str(path) for key, path in artifacts.items()},
        networks=[],
        go_terms_included=False,
        feature_label="ligand-receptor interaction",
        message=(
            # Say that nothing was tested. The reader otherwise sees a finished run with
            # empty p-value and FDR columns and no reason given for either.
            "Cell-communication contrast finished. Fewer than 2 samples in a group, so "
            "no statistical test was run: interactions are ranked by effect size "
            "(delta_score), and the p-value and FDR columns are empty."
            if comparison_mode == "single_sample_direct_contrast"
            else "Cell-communication differential comparison finished."
        ),
        progress=95,
    )
    store.append_log(
        job_id,
        f"Cell-communication differential complete: interactions={detailed.shape[0]} "
        f"tested={bool(tested)} output={comparison_path}")
    return {
        "artifacts": artifacts,
        "networks": [],
        "run_id": run_root.name,
        "go_terms_included": False,
        "modality": "cell_communication",
    }


# ------------------------------------------------------ LARGE_DATASET_DESIGN.md step A
#
# A job of CELLHARMONY_BUNDLE_MIN_CELLS cells or more (default 10,000) writes
# outputs/bundle/ in the scalable_viewer format, through precompute.py's own command line
# and its parallel builder (visualization/scalable_viewer/fast_store.py). webapp/app.py
# then serves that job's matrices from the bundle's memory maps instead of reading each
# result h5ad whole (webapp/job_bundle.py). A job below the threshold is unchanged. A
# failed build leaves the job completed and served from its h5ad, and says why.

_BUNDLE_PREFIX = "job"


def _bundle_min_cells() -> Tuple[Optional[int], str]:
    raw = os.environ.get("CELLHARMONY_BUNDLE_MIN_CELLS", "10000")
    try:
        value = int(str(raw).strip())
    except ValueError:
        return None, f"CELLHARMONY_BUNDLE_MIN_CELLS={raw!r} is not an integer"
    if value < 0:
        return None, f"CELLHARMONY_BUNDLE_MIN_CELLS={value} is negative"
    return value, ""


def _build_job_bundle(store: JobStore, job_id: str, combined_h5ad_path: Path,
                      cluster_key: str, modality_artifacts: Dict[str, Dict[str, object]],
                      modalities_payload: Dict[str, object]) -> Dict[str, object]:
    """Write outputs/bundle/ for a large job and return the record stored as meta['bundle']."""
    import subprocess
    import sys
    import time as _time

    import h5py

    threshold, problem = _bundle_min_cells()
    with h5py.File(str(combined_h5ad_path), "r") as fh:
        x = fh["X"]
        shape = (tuple(int(v) for v in x.attrs["shape"]) if isinstance(x, h5py.Group)
                 else tuple(int(v) for v in x.shape))
        has_umap = "obsm" in fh and "X_umap" in fh["obsm"]
        # Compact only the serving copy of log-transformed RNA. Analytical matrices
        # and linear imputed modalities retain their original precision.
        rna_dtype = "float16" if "uns" in fh and "log1p" in fh["uns"] else "float32"
    n_cells = int(shape[0])
    record: Dict[str, object] = {"status": "skipped", "n_cells": n_cells,
                                 "threshold": threshold}
    if threshold is None:
        record["reason"] = problem
        store.append_log(job_id, f"[bundle] skipped: {problem}")
        return record
    if n_cells < threshold:
        record["reason"] = f"{n_cells:,} cells, below CELLHARMONY_BUNDLE_MIN_CELLS={threshold:,}"
        store.append_log(job_id, f"[bundle] skipped: {record['reason']}")
        return record
    if not has_umap:
        # precompute.py would otherwise compute its own embedding, which the job does not
        # serve and which costs minutes; the job keeps its h5ad path instead.
        record["reason"] = f"{combined_h5ad_path.name} carries no obsm['X_umap']"
        store.append_log(job_id, f"[bundle] skipped: {record['reason']}")
        return record

    out_dir = store.outputs_dir(job_id) / "bundle"
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = store.logs_dir(job_id) / "bundle_build.log"
    labels = {str(e.get("id")): e for e in (modalities_payload or {}).get("available", [])}
    sources: Dict[str, str] = {"rna": str(combined_h5ad_path)}
    cmd = [sys.executable, "-m", "altanalyze3.components.visualization.scalable_viewer.precompute",
           "--h5ad", str(combined_h5ad_path), "--out", str(out_dir),
           "--prefix", _BUNDLE_PREFIX, "--dataset-id", str(job_id),
           "--cluster-key", str(cluster_key), "--layer", "X",
           "--embedding-from", "obsm:X_umap", "--expr-builder", "parallel",
           "--expr-dtype", rna_dtype]
    skipped_modalities: Dict[str, str] = {}
    for modality_id, entry in sorted((modality_artifacts or {}).items()):
        if modality_id == "rna":
            continue
        path = str((entry or {}).get("h5ad") or "").strip()
        if not path or not Path(path).is_file():
            skipped_modalities[modality_id] = "no per-cell h5ad"
            continue
        with h5py.File(path, "r") as fh:
            x = fh["X"]
            rows = int(x.attrs["shape"][0]) if isinstance(x, h5py.Group) else int(x.shape[0])
        if rows != n_cells:
            skipped_modalities[modality_id] = f"{rows:,} rows, not one per cell ({n_cells:,})"
            continue
        sources[modality_id] = path
        info = labels.get(modality_id) or {}
        cmd += ["--modality", f"{modality_id}={path}",
                "--modality-expr-dtype", f"{modality_id}=float32"]
        if info.get("label"):
            cmd += ["--modality-label", f"{modality_id}={info['label']}"]
        if info.get("feature_label"):
            cmd += ["--modality-feature-label", f"{modality_id}={info['feature_label']}"]
    repo_root = Path(__file__).resolve().parents[4]      # the checkout holding altanalyze3/
    env = dict(os.environ)
    env["PYTHONPATH"] = str(repo_root) + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    store.update_job(job_id, progress=97, message="cellHarmony step 10 of 10: building the serving bundle.")
    store.append_log(job_id, f"[bundle] building for {n_cells:,} cells (threshold {threshold:,}): "
                             f"{', '.join(sources)}; log {log_path}")
    started = _time.time()
    with open(log_path, "w", encoding="utf-8") as log_fh:
        log_fh.write("$ " + " ".join(cmd) + "\n")
        log_fh.flush()
        proc = subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT, env=env,
                              cwd=str(repo_root))
    seconds = round(_time.time() - started, 1)
    record.update({"seconds": seconds, "log": str(log_path), "returncode": int(proc.returncode),
                   "skipped_modalities": skipped_modalities, "rna_expr_dtype": rna_dtype})
    if proc.returncode != 0:
        tail = log_path.read_text(encoding="utf-8", errors="replace").strip().splitlines()[-5:]
        record.update({"status": "failed", "message": " | ".join(tail)})
        store.append_log(job_id, f"[bundle] FAILED after {seconds}s (exit {proc.returncode}); "
                                 f"the job is served from its h5ad files. See {log_path}")
        return record
    provenance_source = store.outputs_dir(job_id) / "model_provenance.json"
    if provenance_source.exists():
        import shutil
        shutil.copy2(provenance_source, out_dir / "model_provenance.json")
    record.update({"status": "completed", "dir": str(out_dir), "prefix": _BUNDLE_PREFIX,
                   "sources": sources,
                   "built_utc": datetime.utcnow().isoformat(timespec="seconds") + "Z",
                   "builder": "precompute.py --expr-builder parallel"})
    store.append_log(job_id, f"[bundle] built in {seconds}s: {out_dir}"
                             + (f"; not bundled: {skipped_modalities}" if skipped_modalities else ""))
    return record


def run_cellharmony_pipeline(
    job_id: str,
    store: JobStore,
    registry_path: Path,
    *,
    export_approx_pdfs: bool = True,
    h5ad_compression: Optional[str] = "lzf",
    build_bundle: bool = True,
    allow_empty_alignment: bool = False,
) -> Dict[str, Path]:
    """
    Execute the production cellHarmony-lite + approximate UMAP workflow for a job.

    Returns
    -------
    Dict[str, Path]
        Mapping of artifact identifiers to their on-disk locations.
    """

    meta = store.get_job(job_id)
    existing = (meta.get("qc") or {}).get("analysis_mode") == "existing"
    if existing:
        from ..webapp.existing_annotations import inspect_annotations, upload_paths, validate_slots
        report = inspect_annotations(upload_paths(meta, store.uploads_dir(job_id)))
        validate_slots(report, meta.get("qc") or {})
    # A reference in this mode selects optional prediction models only; its
    # annotation and coordinates are never used for alignment or placement.
    reference_entry = (_lookup_reference(meta["species"], meta["reference"], registry_path)
                       if not existing or meta.get("reference") not in {None, "", "existing"} else {})
    if not existing:
        _ensure_reference_fields(reference_entry)
    from ..analysis_record import capture_execution
    capture_execution(store, job_id, reference=reference_entry, effective={
        "export_approx_pdfs": export_approx_pdfs, "h5ad_compression": h5ad_compression,
        "build_bundle": build_bundle, "allow_empty_alignment": allow_empty_alignment})
    store.append_log(job_id, "Reference metadata loaded.")
    default_gene = _first_reference_gene(reference_entry["states_tsv"]) if not existing else None

    uploads_dir = store.uploads_dir(job_id)
    outputs_dir = store.outputs_dir(job_id)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    h5_files, h5ad_file = _split_uploads(meta["files"], uploads_dir)
    bounded_h5ad = False
    multiple_h5ad = isinstance(h5ad_file, list)
    if h5ad_file:
        from ..mapped_h5ad import inspect_h5ad, merge_h5ads, needs_disk_backed_import
        if isinstance(h5ad_file, list):
            store.append_log(job_id, 'Merging H5AD uploads on disk, retaining the union of features and upload identities.')
            h5ad_file = str(merge_h5ads(h5ad_file, outputs_dir / '.h5ad_work'))
            bounded_h5ad = True
        header = inspect_h5ad(h5ad_file)
        bounded_h5ad = bounded_h5ad or needs_disk_backed_import([header])
        store.append_log(job_id, f"[mem] H5AD import backend={'disk-backed' if bounded_h5ad else 'in-memory'} "
                         f"cells={header['cells']} genes={header.get('genes', 'unknown')} "
                         f"uncompressed_matrix_bytes={header['matrix_bytes']}")
    qc = meta.get("qc", {})
    selected_impute_modalities = _selected_impute_modalities(meta, reference_entry)
    selected_impute_modality = selected_impute_modalities[0] if selected_impute_modalities else None

    store.append_log(job_id, "Use Existing: QC and standard downstream analyses; no alignment or clustering." if existing else "Running cellHarmony_lite pipeline.")
    store.append_log(
        job_id,
        (
            ("[params] existing " if existing else "[params] alignment ")
            + f"input_mode={'multi_h5ad' if multiple_h5ad else 'single_h5ad' if h5ad_file else 'multi_h5'} "
            f"n_h5={len(h5_files)} "
            f"h5ad={'yes' if h5ad_file else 'no'} "
            f"reference={reference_entry.get('states_tsv', 'none')} "
            f"min_genes={int(qc.get('min_genes', 200))} "
            f"min_cells={int(qc.get('min_cells', 3))} "
            f"min_counts={int(qc.get('min_counts', 500))} "
            f"mit_percent={int(qc.get('mit_percent', 10))} "
            f"align_cutoff={float(qc.get('align_cutoff', 0.1))} "
            f"ambient_correction={str(qc.get('ambient_correction', 'no'))} "
            f"impute_modalities={','.join(selected_impute_modalities) or 'none'} "
            "identify_markers=True"
        ),
    )
    ambient_correction = str(qc.get("ambient_correction", "no") or "no").strip().lower()
    ambient_rho = "auto" if ambient_correction == "yes" else None
    # QC-passed cells below the alignment cutoff, written for scALABLE-discover. Only a file this
    # run wrote is offered: a rerun that drops no cell must not list the previous run's file.
    unaligned_h5ad_path = outputs_dir / "qc_passed_unaligned_cells.h5ad"
    alignment_started = datetime.now().timestamp()
    _, combined_adata = cellHarmony_lite.combine_and_align_h5(
        h5_files=h5_files,
        h5ad_file=h5ad_file,
        cellharmony_ref=None if existing else reference_entry["states_tsv"],
        output_dir=str(outputs_dir),
        export_cptt=False,
        export_h5ad=False,
        min_genes=int(qc.get("min_genes", 200)),
        min_cells=int(qc.get("min_cells", 3)),
        min_counts=int(qc.get("min_counts", 500)),
        mit_percent=int(qc.get("mit_percent", 10)),
        generate_umap=False,
        save_adata=False,
        unsupervised_cluster=False,
        alignment_mode="cosine",
        min_alignment_score=float(qc.get("align_cutoff", 0.1)),
        gene_translation_file=None,
        metacell_align=False,
        ambient_correct_cutoff=ambient_rho,
        ambient_memory_efficient=True,
        concat_on_disk=True,
        concat_batch_size=1,
        stream_10x_inputs=True,
        return_adata=True,
        unaligned_h5ad=str(unaligned_h5ad_path),
        bounded_h5ad=bounded_h5ad,
        qc_normalized_input=existing,
        existing_counts_source=qc.get("existing_counts_source", "auto") if existing else None,
    )

    assignments_path = outputs_dir / "cellHarmony_lite_assignments.txt"
    combined_h5ad_path = outputs_dir / "combined_with_umap_and_markers.h5ad"
    if existing:
        from ..webapp.existing_workflow import prepare_annotations
        query_cluster_key = prepare_annotations(combined_adata, meta, store, job_id)
        combined_adata.obs[[query_cluster_key]].to_csv(assignments_path, sep="\t", index_label="CellBarcode")
        default_gene = str(combined_adata.var_names[0]) if combined_adata.n_vars else None
    else:
        if not assignments_path.exists():
            raise FileNotFoundError("cellHarmony-lite assignments file missing.")
        query_cluster_key = Path(reference_entry["states_tsv"]).stem
    reference_cluster_key = query_cluster_key if existing else reference_entry.get("cluster_key", query_cluster_key)

    if allow_empty_alignment and combined_adata.n_obs == 0:
        # Both still has an independent ICGS3 branch. An empty alignment is a
        # valid assignment result, not a reason to discard unaligned cells.
        combined_adata.obsm["X_umap"] = np.empty((0, 2), dtype=np.float32)
        approx_mod.ensure_h5ad_compat_for_write(combined_adata)
        combined_adata.write_h5ad(combined_h5ad_path, compression=_normalize_h5ad_compression(h5ad_compression))
        artifacts = {"combined_h5ad": combined_h5ad_path, "assignments": assignments_path}
        for key, path in artifacts.items():
            store.add_artifact(job_id, key, path)
        store.update_job(job_id, cluster_key=query_cluster_key, reference_cluster_key=reference_cluster_key,
                         reference_coords_tsv=reference_entry["reference_coords_tsv"],
                         reference_clusters_tsv=reference_entry["reference_clusters_tsv"],
                         marker_analysis={}, marker_analysis_by_modality={}, fastcomm_analysis={"enabled": False},
                         modalities=_modalities_payload([]), modality_artifacts={"rna": {"h5ad": str(combined_h5ad_path)}},
                         message="No cells passed the reference alignment threshold; continuing ICGS3.")
        return artifacts

    marker_archive_path: Optional[Path] = None
    marker_analysis: Dict[str, object] = {}
    marker_analysis_by_modality: Dict[str, Dict[str, object]] = {}
    marker_output_options = _marker_output_options(meta)
    store.update_job(
        job_id,
        progress=72,
        message="cellHarmony step 6 of 10: MarkerFinder markers and regulatory networks.",
    )
    store.append_log(job_id, "Identifying cell-state marker genes.")
    store.append_log(
        job_id,
        (
            "[params] markerfinder "
            f"cluster_key={query_cluster_key} top_n=50 output_options={marker_output_options} "
            "marker_method=markerfinder export_networks=True network_top_n=1000 "
            f"grn_species={meta.get('species')} "
            f"network_jobs={max(1, min(4, os.cpu_count() or 1))} "
            "write_heatmap_tsv=False write_expression_tsv=False write_heatmap_cache=True"
        ),
    )
    marker_dir = outputs_dir / "marker_heatmap"
    marker_dir.mkdir(parents=True, exist_ok=True)
    marker_input_options = {}
    marker_input_recovery = {}
    marker_call_options = dict(
        cluster_key=query_cluster_key,
        out=str(marker_dir / "cell_state_marker_heatmap.pdf"),
        top_n=50, marker_method="markerfinder", seed=0,
        export_networks=True, network_top_n=1000,
        network_jobs=max(1, min(4, os.cpu_count() or 1)),
        species=meta.get("species"), **marker_output_options,
    )
    try:
        try:
            marker_outputs = marker_mod.generate_marker_heatmap_from_adata(combined_adata, **marker_call_options)
        except marker_mod._load_marker_finder().MarkerFinderInputError as original_error:
            try:
                marker_input, marker_input_options, marker_input_recovery = prepare_marker_input(combined_adata)
            except RecoveryUnavailable as recovery_error:
                store.append_log(job_id, f"[marker-recovery] Original validation: {original_error}")
                store.append_log(job_id, f"[marker-recovery] {recovery_error}")
                raise
            if marker_input_recovery['method'] == 'verified_linear_source':
                store.append_log(job_id, '[qc] Imported X failed MarkerFinder scaling validation; '
                    f"using verified {marker_input_recovery['source']} with scale_data=True through the standard MarkerFinder hook. "
                    'Supplied X, source matrices and saved coordinates are retained; RNA scaling validation stays enabled.')
            else:
                store.append_log(job_id, '[marker-recovery] Imported X failed MarkerFinder scaling validation; '
                    f"a separate processed-abundance working matrix was recovered using log base {marker_input_recovery['log_base']:.8g} "
                    f"({marker_input_recovery['scale_evidence']}) and native MarkerFinder median-total log2 normalization. "
                    'Raw counts were not reconstructed. Supplied RNA, genes, cells and coordinates are retained; scaling validation stays enabled.')
            # AnnData cannot serialize a heterogeneous list of diagnostic dicts.
            # Keep the complete record as JSON, as well as structured job metadata.
            combined_adata.uns['scalable_marker_input_recovery'] = json.dumps(marker_input_recovery)
            marker_outputs = marker_mod.generate_marker_heatmap_from_adata(
                marker_input, **marker_call_options, **marker_input_options)
    except RecoveryUnavailable as error:
        marker_outputs = None
        marker_analysis = {
            "enabled": False, "cluster_key": query_cluster_key, "status": "needs_verified_expression_scale",
            "message": str(error),
        }
    except marker_mod.NoMarkersSelectedError:
        marker_outputs = None
        marker_analysis = {
            "enabled": False, "cluster_key": query_cluster_key,
            "message": "No markers passed selection; expression and differential views remain available.",
        }
    if marker_outputs is not None:
        store.update_job(
            job_id,
            progress=78,
            message="Exporting NetPerspective marker networks.",
        )
        marker_archive_path = outputs_dir / "cell_state_marker_genes.zip"
        _write_selected_zip(marker_dir, marker_archive_path, suffixes=(".pdf", ".tsv", ".png", ".npz"),
                            exclude_paths=() if marker_outputs.get("pdf") else
                            (marker_dir / "cell_state_marker_heatmap.pdf",))
        marker_analysis = {
            "enabled": True,
            "cluster_key": query_cluster_key,
            "centroids_tsv": str(marker_outputs["centroids_tsv"]),
            "markers_tsv": str(marker_outputs["markers_tsv"]),
            "archive": str(marker_archive_path),
            "networks": marker_outputs.get("networks", []),
            "output_options": marker_output_options,
            "input_options": marker_input_options,
            "input_recovery": marker_input_recovery,
            "timings": marker_outputs.get("timings", {}),
        }
        if marker_outputs.get("pdf"):
            marker_analysis["heatmap_pdf"] = str(marker_outputs["pdf"])
        if marker_outputs.get("heatmap_tsv"):
            marker_analysis["heatmap_tsv"] = str(marker_outputs["heatmap_tsv"])
        if marker_outputs.get("heatmap_cache"):
            marker_analysis["heatmap_cache"] = str(marker_outputs["heatmap_cache"])
        if marker_outputs.get("heatmap_column_tsv"):
            marker_analysis["expression_tsv"] = str(marker_outputs["heatmap_column_tsv"])
    marker_analysis_by_modality["rna"] = dict(marker_analysis)
    store.append_log(job_id, "Cell-state marker gene export complete." if marker_outputs is not None else
                     f"[warning] MarkerFinder unavailable: {marker_analysis['message']}")

    resolved_h5ad_compression = _normalize_h5ad_compression(h5ad_compression)
    if existing:
        from ..webapp.existing_workflow import supplied_embedding_result
        approx_result = supplied_embedding_result(combined_adata, query_cluster_key, store, job_id)
        reference_adata = None
    else:
        store.update_job(job_id, progress=82, message="cellHarmony step 7 of 10: approximate UMAP placement.")
        store.append_log(job_id, "Running approximate UMAP placement.")
        store.append_log(
            job_id,
            (
                "[params] approximate_umap "
                f"query_cluster_key={query_cluster_key} "
                f"reference_cluster_key={reference_cluster_key} "
                f"umap_key=X_umap jitter=0.05 num_reference_cells=1 export_pdf={bool(export_approx_pdfs)} "
                f"h5ad_compression={resolved_h5ad_compression or 'none'}"
            ),
        )
        reference_adata = approx_mod._load_reference_from_tsv(
            reference_entry["reference_coords_tsv"],
            reference_entry["reference_clusters_tsv"],
            umap_key="X_umap",
            cluster_key=reference_cluster_key,
        )
        approx_result = approx_mod.approximate_umap(
            query=combined_adata,
            reference=reference_adata,
            query_cluster_key=query_cluster_key,
            reference_cluster_key=reference_cluster_key,
            umap_key="X_umap",
            jitter=0.05,
            num_reference_cells=1,
            copy_query=False,
        )
    modality_artifacts: Dict[str, Dict[str, str]] = {
        "rna": {
            "h5ad": str(combined_h5ad_path),
        }
    }
    imported_modalities = []
    if existing:
        from ..webapp.existing_workflow import reuse_embedded_modalities
        imported, imported_markers, warnings = reuse_embedded_modalities(
            combined_adata, outputs_dir, selected_impute_modalities, query_cluster_key, meta, resolved_h5ad_compression)
        modality_artifacts.update(imported)
        marker_analysis_by_modality.update(imported_markers)
        imported_modalities = list(imported)
        for warning in warnings:
            store.append_log(job_id, '[existing] WARNING: ' + warning)
        store.update_job(job_id, existing_warnings=warnings)
    modalities_payload = _modalities_payload(selected_impute_modalities + imported_modalities)
    # Do not advertise a GRN TF layer unless its values are actually present.
    if existing:
        modalities_payload["available"] = [m for m in modalities_payload["available"]
            if m["id"] in modality_artifacts or m["id"] in selected_impute_modalities or
               (m["id"] == "grn_tf" and "grn" in selected_impute_modalities)]
    disk_imputation = approx_result.query_adata.n_obs >= int(os.getenv('CELLHARMONY_DISK_ANALYSIS_MIN_CELLS', '20000'))

    if "lipids" in selected_impute_modalities:
        store.update_job(job_id, progress=88, message="cellHarmony step 8 of 10: lipid imputation.")
        store.append_log(job_id, "Running rna2lipid lipid imputation.")
        lipid_impute_config = _reference_impute_config(reference_entry, "lipids")
        store.append_log(
            job_id,
            "[params] rna2lipid bundle="
            f"{lipid_impute_config.get('bundle_path') or 'default'} "
            "input=aligned_query_adata modality=lipids",
        )
        lipid_adata, lipid_summary = _build_imputed_lipid_adata(
            approx_result.query_adata, reference_entry
        )
        store.append_log(
            job_id,
            "[params] rna2lipid resolved bundle="
            f"{lipid_summary.get('bundle_path')} "
            f"architecture={lipid_summary.get('architecture')} "
            f"lipids={lipid_summary.get('output_lipid_count')} "
            f"matched_genes={lipid_summary.get('matched_genes')}/{lipid_summary.get('model_gene_count')}",
        )
        lipid_h5ad_path = outputs_dir / "combined_with_umap_and_markers_lipids.h5ad"
        approx_result.query_adata.obsm["X_lipids"] = np.asarray(lipid_adata.X)
        approx_result.query_adata.uns["lipid_feature_names"] = lipid_adata.var_names.astype(str).tolist()
        approx_result.query_adata.uns.setdefault("imputed_modalities", {})["lipids"] = {
            "obsm_key": "X_lipids", "feature_names_key": "lipid_feature_names", "summary": lipid_summary,
        }
        approx_mod.ensure_h5ad_compat_for_write(lipid_adata)
        lipid_adata.write(lipid_h5ad_path, compression=resolved_h5ad_compression)
        modality_artifacts["lipids"] = {
            "h5ad": str(lipid_h5ad_path),
        }

        marker_analysis_by_modality["lipids"] = _emit_modality_marker_heatmap(
            "lipids", lipid_adata, outputs_dir, query_cluster_key, meta)
        store.append_log(job_id, "rna2lipid lipid imputation complete.")

    if "adt" in selected_impute_modalities:
        store.update_job(job_id, progress=88, message="cellHarmony step 8 of 10: ADT imputation.")
        store.append_log(job_id, "Running rna2adt ADT imputation.")
        adt_impute_config = _reference_impute_config(reference_entry, "adt")
        adt_bundle_desc = adt_impute_config.get("bundle_path") or "default"
        adt_scale_desc = _normalize_expression_scale(adt_impute_config.get("expression_scale"), default="default")
        store.append_log(
            job_id,
            f"[params] rna2adt bundle={adt_bundle_desc} input=aligned_query_adata modality=adt expression_scale={adt_scale_desc}",
        )
        adt_adata, adt_summary = _build_imputed_adt_adata(
            approx_result.query_adata,
            reference_entry,
            cluster_obs_col=query_cluster_key,
        )
        adt_h5ad_path = outputs_dir / "combined_with_umap_and_markers_adt.h5ad"
        if not disk_imputation:
            approx_result.query_adata.obsm["X_adt"] = np.asarray(adt_adata.X, dtype=np.float32)
        approx_result.query_adata.uns["adt_feature_names"] = adt_adata.var_names.astype(str).tolist()
        approx_result.query_adata.uns["imputed_modalities"] = {
            "adt": {
                "obsm_key": "X_adt",
                "feature_names_key": "adt_feature_names",
                "summary": adt_summary,
            }
        }
        approx_mod.ensure_h5ad_compat_for_write(adt_adata)
        adt_adata.write(adt_h5ad_path, compression=resolved_h5ad_compression)
        modality_artifacts["adt"] = {
            "h5ad": str(adt_h5ad_path),
        }

        marker_analysis_by_modality["adt"] = _emit_modality_marker_heatmap(
            "adt", adt_adata, outputs_dir, query_cluster_key, meta)
        if disk_imputation:
            approx_result.query_adata.uns['imputed_modalities']['adt'].pop('obsm_key', None)
            approx_result.query_adata.uns['imputed_modalities']['adt']['h5ad'] = str(adt_h5ad_path)
            adt_adata = None
        store.append_log(job_id, "rna2adt ADT imputation complete.")

    if "metabolite" in selected_impute_modalities:
        store.update_job(job_id, progress=88, message="cellHarmony step 8 of 10: metabolite imputation.")
        store.append_log(job_id, "Running rna2metabolite imputation.")
        met_h5ad_path = outputs_dir / "combined_with_umap_and_markers_metabolite.h5ad"
        met_diff_path = outputs_dir / "combined_with_umap_and_markers_metabolite_pseudobulk.h5ad"
        met_adata, met_diff_adata, met_summary = _build_imputed_metabolite_adata(
            approx_result.query_adata, reference_entry, cluster_obs_col=query_cluster_key,
            output_path=met_h5ad_path if disk_imputation else None, compression=resolved_h5ad_compression)
        if not disk_imputation:
            approx_result.query_adata.obsm["X_metabolite"] = np.asarray(met_adata.X, dtype=np.float32)
        approx_result.query_adata.uns["metabolite_feature_names"] = met_adata.var_names.astype(str).tolist()
        approx_result.query_adata.uns.setdefault("imputed_modalities", {})["metabolite"] = {
            "obsm_key": "X_metabolite", "feature_names_key": "metabolite_feature_names", "summary": met_summary}
        if not disk_imputation:
            approx_mod.ensure_h5ad_compat_for_write(met_adata)
            met_adata.write(met_h5ad_path, compression=resolved_h5ad_compression)
        approx_mod.ensure_h5ad_compat_for_write(met_diff_adata)
        met_diff_adata.write(met_diff_path, compression=resolved_h5ad_compression)
        modality_artifacts["metabolite"] = {"h5ad": str(met_h5ad_path),
                                           "differential_h5ad": str(met_h5ad_path),
                                           "pseudobulk_h5ad": str(met_diff_path)}
        marker_analysis_by_modality["metabolite"] = _emit_modality_marker_heatmap(
            "metabolite", met_adata, outputs_dir, query_cluster_key, meta)
        if disk_imputation:
            info = approx_result.query_adata.uns['imputed_modalities']['metabolite']
            info.pop('obsm_key', None)
            info['h5ad'] = str(met_h5ad_path)
            met_adata._analysis_h5_handle.close()
            met_adata = met_diff_adata = None
        store.append_log(job_id, "rna2metabolite imputation complete.")

    if "lipid" in selected_impute_modalities:
        store.update_job(job_id, progress=88, message="cellHarmony step 8 of 10: AML lipid imputation.")
        store.append_log(job_id, "Running rna2lipid (AML) imputation.")
        lip_h5ad_path = outputs_dir / "combined_with_umap_and_markers_lipid.h5ad"
        lip_diff_path = outputs_dir / "combined_with_umap_and_markers_lipid_pseudobulk.h5ad"
        lip_adata, lip_diff_adata, lip_summary = _build_imputed_lipid_aml_adata(
            approx_result.query_adata, reference_entry, cluster_obs_col=query_cluster_key,
            output_path=lip_h5ad_path if disk_imputation else None, compression=resolved_h5ad_compression)
        if not disk_imputation:
            approx_result.query_adata.obsm["X_lipid"] = np.asarray(lip_adata.X, dtype=np.float32)
        approx_result.query_adata.uns["lipid_feature_names"] = lip_adata.var_names.astype(str).tolist()
        approx_result.query_adata.uns.setdefault("imputed_modalities", {})["lipid"] = {
            "obsm_key": "X_lipid", "feature_names_key": "lipid_feature_names", "summary": lip_summary}
        if not disk_imputation:
            approx_mod.ensure_h5ad_compat_for_write(lip_adata)
            lip_adata.write(lip_h5ad_path, compression=resolved_h5ad_compression)
        approx_mod.ensure_h5ad_compat_for_write(lip_diff_adata)
        lip_diff_adata.write(lip_diff_path, compression=resolved_h5ad_compression)
        modality_artifacts["lipid"] = {"h5ad": str(lip_h5ad_path),
                                      "differential_h5ad": str(lip_h5ad_path),
                                      "pseudobulk_h5ad": str(lip_diff_path)}
        marker_analysis_by_modality["lipid"] = _emit_modality_marker_heatmap(
            "lipid", lip_adata, outputs_dir, query_cluster_key, meta)
        if disk_imputation:
            info = approx_result.query_adata.uns['imputed_modalities']['lipid']
            info.pop('obsm_key', None)
            info['h5ad'] = str(lip_h5ad_path)
            lip_adata._analysis_h5_handle.close()
            lip_adata = lip_diff_adata = None
        store.append_log(job_id, "rna2lipid (AML) imputation complete.")

    if "grn" in selected_impute_modalities:
        store.update_job(job_id, progress=88, message="cellHarmony step 8 of 10: GRN and TF activity imputation.")
        store.append_log(job_id, "Running rna2grn imputation.")
        grn_edges_path = outputs_dir / "combined_with_umap_and_markers_grn_edges.h5ad"
        (grn_tf_adata, grn_edges_adata, grn_edges_pseudobulk, grn_tf_pseudobulk,
         grn_summary) = _build_imputed_grn_adata(
            approx_result.query_adata, reference_entry, cluster_obs_col=query_cluster_key,
            edge_output_path=grn_edges_path, compression=resolved_h5ad_compression)
        grn_h5ad_path = outputs_dir / "combined_with_umap_and_markers_grn_tf.h5ad"
        grn_tf_diff_path = outputs_dir / "combined_with_umap_and_markers_grn_tf_pseudobulk.h5ad"
        grn_edges_path = outputs_dir / "combined_with_umap_and_markers_grn_edges.h5ad"
        grn_edges_pb_path = outputs_dir / "combined_with_umap_and_markers_grn_edges_pseudobulk.h5ad"
        if not disk_imputation:
            approx_result.query_adata.obsm["X_grn_tf"] = np.asarray(grn_tf_adata.X, dtype=np.float32)
        approx_result.query_adata.uns["grn_tf_feature_names"] = grn_tf_adata.var_names.astype(str).tolist()
        approx_result.query_adata.uns.setdefault("imputed_modalities", {})["grn_tf"] = {
            "obsm_key": "X_grn_tf", "feature_names_key": "grn_tf_feature_names", "summary": grn_summary}
        approx_mod.ensure_h5ad_compat_for_write(grn_tf_adata)
        grn_tf_adata.write(grn_h5ad_path, compression=resolved_h5ad_compression)
        # The edge matrix was written block by block during prediction.
        approx_mod.ensure_h5ad_compat_for_write(grn_edges_pseudobulk)
        grn_edges_pseudobulk.write(grn_edges_pb_path, compression=resolved_h5ad_compression)
        approx_mod.ensure_h5ad_compat_for_write(grn_tf_pseudobulk)
        grn_tf_pseudobulk.write(grn_tf_diff_path, compression=resolved_h5ad_compression)
        # `h5ad` is the per-cell edge matrix, so a cell comparison tests cells. The
        # pseudobulk matrix stays available under its own key for the pseudobulk
        # comparison; it is no longer the only thing a differential can read.
        modality_artifacts["grn"] = {
            "h5ad": str(grn_edges_path), "differential_h5ad": str(grn_edges_path),
            "pseudobulk_h5ad": str(grn_edges_pb_path),
            # The network draws one aggregate edge score per sample and cell state, so it
            # keeps the pseudobulk matrix. Only the differential follows the reader's
            # cells-or-pseudobulk selection.
            "network_h5ad": str(grn_edges_pb_path)}
        # TF activity is predicted per cell, so a cells comparison tests cells. The
        # (sample x cell-state) aggregate stays available for a pseudobulk comparison.
        # Pointing `differential_h5ad` at the aggregate made every cell state fail the
        # cell-level minimum, exactly as it did for GRN edges.
        modality_artifacts["grn_tf"] = {
            "h5ad": str(grn_h5ad_path), "differential_h5ad": str(grn_h5ad_path),
            "pseudobulk_h5ad": str(grn_tf_diff_path)}
        marker_analysis_by_modality["grn_tf"] = _emit_modality_marker_heatmap(
            "grn_tf", grn_tf_adata, outputs_dir, query_cluster_key, meta)
        if disk_imputation:
            info = approx_result.query_adata.uns['imputed_modalities']['grn_tf']
            info.pop('obsm_key', None)
            info['h5ad'] = str(grn_h5ad_path)
            grn_tf_adata = grn_edges_pseudobulk = grn_tf_pseudobulk = None
        store.append_log(job_id, "rna2grn imputation complete.")

    approx_mod.ensure_h5ad_compat_for_write(approx_result.query_adata)
    store.update_job(job_id, progress=89, message="cellHarmony step 8 of 10: saving RNA, counts and predicted modalities.")
    approx_result.query_adata.write(combined_h5ad_path, compression=resolved_h5ad_compression)
    analysis_workspace = getattr(approx_result.query_adata, '_matrix_workspace', None)
    if analysis_workspace is not None:
        # HDF5 export reads every retained layer. Release those clean pages
        # before communication buffers overlap them; all matrices remain usable.
        analysis_workspace.release_pages()
    store.append_log(job_id, "RNA and count matrices saved; work-array pages released.")

    prefix = outputs_dir / "approximate"
    prefix.mkdir(parents=True, exist_ok=True)
    if existing:
        label = store.get_job(job_id).get("existing_embedding_label", "Embedding")
        supplied = approx_result.coordinates.rename(columns={"umap_0": f"{label} 1", "umap_1": f"{label} 2"})
        supplied.to_csv(prefix / "supplied_coordinates.tsv", sep="\t", index_label="CellBarcode")
        combined_adata.obs[[query_cluster_key]].join(supplied).to_csv(assignments_path, sep="\t", index_label="CellBarcode")
        text_outputs = {}
    else:
        text_outputs = approx_result.write_text_outputs(prefix)
        _append_umap_to_assignments(assignments_path, Path(text_outputs["coordinates"]))
    annotated_pdf = None
    plain_pdf = None
    if export_approx_pdfs and not existing:
        annotated_pdf, plain_pdf = approx_result.write_comparison_pdf(
            reference_adata=reference_adata,
            umap_key="X_umap",
            reference_cluster_key=reference_cluster_key,
            query_cluster_key=query_cluster_key,
            output_path=prefix.with_name(prefix.name + "-comparison.pdf"),
        )
    else:
        store.append_log(job_id, "Skipping approximate UMAP PDF export (CELLHARMONY_EXPORT_APPROX_PDFS=false).")

    artifacts = {
        "assignments": assignments_path,
        "combined_h5ad": combined_h5ad_path,
    }
    if not existing:
        artifacts.update(umap_coordinates=Path(text_outputs["coordinates"]),
                         umap_placeholder_expression=Path(text_outputs["placeholder_expression"]))
    if annotated_pdf and plain_pdf:
        artifacts["umap_pdf"] = Path(annotated_pdf)
        artifacts["umap_pdf_plain"] = Path(plain_pdf)
    if marker_archive_path is not None:
        artifacts["marker_genes_zip"] = marker_archive_path
    if unaligned_h5ad_path.is_file() and unaligned_h5ad_path.stat().st_mtime >= alignment_started:
        artifacts["unaligned_cells_h5ad"] = unaligned_h5ad_path
    # One consolidated download per modality (h5ad(s) + marker outputs) so multiple selected
    # modalities don't flood the download list with separate files.
    def _bundle_modality_zip(mod_id):
        info = modality_artifacts.get(mod_id) or {}
        marker = marker_analysis_by_modality.get(mod_id, {}) or {}
        members = []
        seen = set()
        for value in (info.get("h5ad"), info.get("differential_h5ad"),
                      marker.get("heatmap_pdf"), marker.get("markers_tsv"),
                      marker.get("centroids_tsv"), marker.get("heatmap_tsv")):
            if value and str(value) not in seen and Path(value).exists():
                seen.add(str(value)); members.append(Path(value))
        if not members:
            return
        zip_path = outputs_dir / f"{mod_id}_results.zip"
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED, compresslevel=1) as zf:
            for member in members:
                zf.write(member, arcname=member.name)
        artifacts[f"imputed_{mod_id}_results_zip"] = zip_path

    for _mod_id in ("lipids", "adt", "metabolite", "lipid", "grn", "grn_tf"):
        if _mod_id in modality_artifacts:
            _bundle_modality_zip(_mod_id)

    fastcnv_analysis: Dict[str, object] = {"enabled": False}
    fastcomm_analysis, fastcomm_artifacts = _run_fastcomm_analysis(
        job_id, store, approx_result.query_adata, combined_h5ad_path, outputs_dir, query_cluster_key, meta)
    artifacts.update(fastcomm_artifacts)

    if _env_truthy("CELLHARMONY_ENABLE_FASTCNV", False):
        species_id = str(meta.get("species", "")).strip().lower()
        if species_id in {"human", "mouse"}:
            store.update_job(job_id, progress=92, message="cellHarmony step 9 of 10: rna2cnv clone analysis.")
            store.append_log(job_id, "Running rna2cnv clone analysis.")
            fastcnv_dir = outputs_dir / "fastCNV"
            fastcnv_dir.mkdir(parents=True, exist_ok=True)
            sample_key = next(
                (candidate for candidate in ("scalable_upload", "sample", "Library", "group") if candidate in approx_result.query_adata.obs.columns),
                None,
            )
            fastcnv_outputs = run_fastcnv(
                FastCNVParams(
                    h5ad=combined_h5ad_path,
                    gene_coordinates=bundled_gene_coordinates(species_id),
                    output_prefix=fastcnv_dir / "fastcnv",
                    state_key=query_cluster_key,
                    sample_key=sample_key,
                    skip_pdf=not _env_truthy("CELLHARMONY_FASTCNV_EXPORT_PDF", True),
                )
            )
            for key, value in fastcnv_outputs.items():
                artifacts[f"fastcnv_{key}"] = Path(value)
            fastcnv_analysis = {
                "enabled": True,
                "species": species_id,
                "state_key": query_cluster_key,
                "sample_key": sample_key,
                "artifacts": {key: str(value) for key, value in fastcnv_outputs.items()},
            }
            store.append_log(job_id, "rna2cnv clone analysis complete.")
        else:
            store.append_log(job_id, f"Skipping rna2cnv: unsupported species '{species_id}'.")
            fastcnv_analysis = {"enabled": False, "message": f"Unsupported species '{species_id}'."}
    for key, path in artifacts.items():
        store.add_artifact(job_id, key, path)

    model_versions = {}
    for modality_id, modality_files in modality_artifacts.items():
        if modality_id == "rna":
            continue
        summary = read_result_provenance(modality_files["h5ad"])
        if not summary.get("model_version_id"):
            if existing and modality_files.get("imported_existing"):
                summary = {"status": "unrecorded_in_uploaded_prediction", "source": "uploaded_h5ad", "modality": modality_id}
            else:
                raise RuntimeError(f"Missing model version provenance for {modality_id} output")
        model_versions[modality_id] = summary
    if fastcomm_analysis.get("enabled"):
        model_versions["fastComm"] = fastcomm_analysis["summary"]
    provenance_path = write_run_provenance(outputs_dir, model_versions, application="scALABLE")
    artifacts["model_provenance"] = provenance_path
    store.add_artifact(job_id, "model_provenance", provenance_path)
    store.update_job(job_id, model_versions=model_versions)

    sample_names = _job_sample_names(meta)
    upload_profile = _upload_profile(meta)
    all_population_columns = _candidate_population_columns(
        combined_h5ad_path,
        preferred=[query_cluster_key, reference_cluster_key],
    )
    population_columns = list(all_population_columns)
    if not upload_profile["allow_alternate_population_fields"]:
        population_columns = [candidate for candidate in all_population_columns if candidate["value"] == query_cluster_key]
        if not population_columns:
            population_columns = [{"value": query_cluster_key, "label": query_cluster_key, "n_categories": 0}]

    sample_fields, sample_values = _candidate_group_fields(
        combined_h5ad_path,
        preferred=["scalable_upload", "Library", "group", "sample"],
        max_categories=None if upload_profile.get("allow_alternate_population_fields") else 120,
    )
    if not upload_profile.get("allow_alternate_population_fields"):
        population_field_values = {
            str(candidate.get("value", "")).strip()
            for candidate in all_population_columns
            if str(candidate.get("value", "")).strip()
        }
        sample_fields = [
            field
            for field in sample_fields
            if str(field.get("value", "")).strip() not in population_field_values
        ]
        sample_values = {
            key: value
            for key, value in sample_values.items()
            if str(key).strip() not in population_field_values
        }
    default_population_col = next(
        (
            candidate["value"]
            for candidate in population_columns
            if candidate["value"] in {query_cluster_key, reference_cluster_key}
        ),
        population_columns[0]["value"] if population_columns else None,
    )
    default_sample_field = None
    if sample_names:
        from types import SimpleNamespace
        adata_for_defaults = SimpleNamespace(obs=_read_h5ad_obs(combined_h5ad_path))
        try:
            default_sample_field, _ = _resolve_samples_for_adata(adata_for_defaults, meta, sample_names)
        except Exception:
            default_sample_field = None
    if not default_sample_field:
        default_sample_field = next(
            (
                candidate["value"]
                for candidate in sample_fields
                if candidate["value"] in {"Library", "group", "sample"}
            ),
            sample_fields[0]["value"] if sample_fields else None,
        )
    max_group_values = max((len(values) for values in sample_values.values()), default=0)
    pseudobulk_allowed = bool(upload_profile.get("single_h5ad") or upload_profile.get("multiple_h5ad") or upload_profile.get("total_files", 0) >= 4 or max_group_values > 5)
    differential_enabled = bool(upload_profile["differential_eligible"])
    differential_modalities = list(modalities_payload["available"])
    if fastcomm_analysis.get("enabled"):
        differential_modalities.append(dict(_MODALITY_DEFINITIONS["cell_communication"]))
    differential_options = {
        "enabled": differential_enabled,
        "sample_names": sample_names,
        "sample_fields": sample_fields,
        "sample_values": sample_values,
        "default_sample_field": default_sample_field,
        "population_columns": population_columns,
        "default_population_col": default_population_col,
        "modalities": differential_modalities,
        "default_modality": modalities_payload["default"],
        "comparison_types": ["cells", "pseudobulk"] if pseudobulk_allowed else ["cells"],
        "upload_profile": upload_profile,
    }

    store.update_job(
        job_id,
        cluster_key=query_cluster_key,
        reference_cluster_key=reference_cluster_key,
        reference_coords_tsv=None if existing else reference_entry["reference_coords_tsv"],
        reference_clusters_tsv=None if existing else reference_entry["reference_clusters_tsv"],
        default_gene=default_gene,
        marker_analysis=marker_analysis,
        marker_analysis_by_modality=marker_analysis_by_modality,
        fastcomm_analysis=fastcomm_analysis,
        fastcnv_analysis=fastcnv_analysis,
        modalities=modalities_payload,
        modality_artifacts=modality_artifacts,
        selected_impute_modality=selected_impute_modality,
        selected_impute_modalities=selected_impute_modalities,
        differential_options=differential_options,
        differential_history={},
        differential=_default_differential_state(
            differential_enabled,
            default_population_col,
            default_sample_field,
            default_modality=modalities_payload["default"],
        ),
        message="cellHarmony step 10 of 10: results ready.",
    )
    if existing:
        store.update_job(job_id, cell_state_layers={"default": query_cluster_key, "layers": [{
            "key": query_cluster_key, "label": "Existing cell states / clusters",
            "marker_analysis": marker_analysis, "marker_analysis_by_modality": marker_analysis_by_modality,
            "fastcomm_analysis": fastcomm_analysis}]},
            message="Use Existing: downstream analyses complete; supplied annotations and embeddings retained.")
    # Everything needed below is on disk. Do not overlap the bundle builder's
    # buffers with RNA layers and all of the per-cell imputation outputs.
    if analysis_workspace is not None:
        analysis_workspace.release_pages()
    analysis_workspace = None
    combined_adata = approx_result = reference_adata = None
    lipid_adata = adt_adata = met_adata = met_diff_adata = None
    lip_adata = lip_diff_adata = None
    grn_tf_adata = grn_edges_adata = grn_edges_pseudobulk = grn_tf_pseudobulk = None
    import gc
    gc.collect()
    # LARGE_DATASET_DESIGN.md step A: large jobs also write a bundle the app serves from.
    bundle_record = (_build_job_bundle(store, job_id, combined_h5ad_path, query_cluster_key,
                                      modality_artifacts, modalities_payload) if build_bundle else {})
    store.update_job(job_id, bundle=bundle_record, message="cellHarmony step 10 of 10: results ready.")
    store.append_log(job_id, "cellHarmony-lite pipeline finished.")
    return artifacts


def _trim_differential_working_data(adata):
    """Release alignment-only matrices before DE makes per-population copies.

    This object is freshly read for the worker; the stored alignment is unchanged.
    Tests use X; pseudobulk aggregation additionally uses the counts layer.
    """
    for name in list(adata.layers):
        if name != "counts":
            del adata.layers[name]
    for name in ("X_adt", "X_lipids", "X_lipid", "X_metabolite", "X_grn_tf"):
        if name in adata.obsm:
            del adata.obsm[name]
    adata.uns.pop("imputed_modalities", None)
    return adata


def _read_differential_h5ad(path, *, disk_backed=False):
    """Read DE inputs without importing wide visualization/imputation copies."""
    import h5py
    from altanalyze3.components.anndata_compat import read_elem
    if disk_backed:
        fh = h5py.File(path, 'r')
        if 'raw' not in fh:
            try:
                kwargs = {key: read_elem(fh[key]) for key in ('obs', 'var', 'uns') if key in fh}
                from altanalyze3.components.anndata_compat import sparse_dataset
                def matrix(node):
                    return node if isinstance(node, h5py.Dataset) else sparse_dataset(node)
                layers = {'counts': matrix(fh['layers/counts'])} if 'counts' in fh.get('layers', {}) else {}
                out = ad.AnnData(X=matrix(fh['X']), layers=layers, **kwargs)
                out._analysis_h5_handle = fh
                from ..disk_differential import bind_broadcast_profiles
                bind_broadcast_profiles(out)
                return out
            except BaseException:
                fh.close()
                raise
        fh.close()
    with h5py.File(path, "r") as fh:
        kwargs = {key: read_elem(fh[key]) for key in ("X", "obs", "var", "uns") if key in fh}
        if "raw" in fh:
            kwargs["raw"] = read_elem(fh["raw"])
        layers = {"counts": read_elem(fh["layers"]["counts"])} if "counts" in fh.get("layers", {}) else {}
        return ad.AnnData(**kwargs, layers=layers)


def _sample_differential_cells(obs, population_col, sample_col, selected_samples, limit=500, scores=None):
    """Highest native score per state/sample, with canonical barcode tie-breaking."""
    from ..differential_sampling import select_cells
    return select_cells(obs, population_col, sample_col, selected_samples, limit, scores)


def _materialize_differential_selection(adata, modality):
    from ..disk_differential import root_and_rows, bounded_materialize
    disk_input = root_and_rows(adata)
    sparse_input = disk_input is not None and getattr(disk_input[0].X, 'format', None) in {'csr', 'csc'}
    # Repeated sparse feature scans are much slower on HDF5. Read only the
    # sampled rows once when their combined X/counts buffers fit this budget.
    # Dense predictions retain the smaller serving/GRN-specific thresholds.
    analysis_budget = 6 * 1024**3 if sparse_input else (4 * 1024**3 if modality == 'grn' else 256 * 1024**2)
    return bounded_materialize(adata, max_bytes=analysis_budget)


def run_cellharmony_differential(job_id: str, store: JobStore) -> Dict[str, object]:
    meta = store.get_job(job_id)
    differential_meta = dict(meta.get("differential") or {})
    config = dict(differential_meta.get("config") or {})

    group1_samples = [str(sample).strip() for sample in config.get("group1_samples", []) if str(sample).strip()]
    group2_samples = [str(sample).strip() for sample in config.get("group2_samples", []) if str(sample).strip()]
    population_col = str(config.get("population_col", "")).strip()
    sample_field = str(config.get("sample_field", "")).strip()
    modality = _normalize_modality_id(config.get("modality"), default="rna")
    modality_info = _modality_definition(modality)
    comparison_type = str(config.get("comparison_type", "cells") or "cells").strip().lower()

    if not population_col:
        raise ValueError("Differential analysis requires a cell-state field.")
    if not group1_samples or not group2_samples:
        raise ValueError("Both differential groups must include at least one sample.")
    overlap = sorted(set(group1_samples) & set(group2_samples))
    if overlap:
        raise ValueError(f"Samples cannot appear in both groups: {', '.join(overlap)}")

    combined_h5ad = (None if modality == "cell_communication"
                     # Build pseudobulks from capped cells, not precomputed
                     # aggregates that used every cell in the original job.
                     else _modality_differential_h5ad_path(meta, modality, "cells"))

    comparison_tag = _comparison_tag(group1_samples, group2_samples)
    run_id = datetime.utcnow().strftime("%Y%m%d-%H%M%S-%f")
    run_root = store.outputs_dir(job_id) / "cellHarmony_differential" / f"{run_id}_{NetPerspective.safe_component(comparison_tag)}"
    heatmap_dir = run_root / "heatmaps"
    deg_dir = run_root / "DEGs"
    cellfreq_dir = run_root / "cell-frequency"
    goelite_dir = run_root / "GeneSetEnrichment"
    network_dir = run_root / "interaction-plots"
    for path in (heatmap_dir, deg_dir, cellfreq_dir, goelite_dir, network_dir):
        path.mkdir(parents=True, exist_ok=True)

    case_label = _group_display_label(group1_samples)
    control_label = _group_display_label(group2_samples)

    from ..analysis_record import capture_execution
    capture_execution(store, job_id, key=f"differential:{run_id}", effective={
        "config": config, "comparison_type": comparison_type,
        "statistical_parameters": _differential_runtime_params(modality, comparison_type)
        if modality != "cell_communication" else {"method": "native fastComm differential"}})

    _update_differential_state(
        store,
        job_id,
        run_id=run_id,
        comparison_tag=comparison_tag,
        case_label=case_label,
        control_label=control_label,
        message="Loading aligned AnnData for differential analysis.",
        progress=15,
    )
    print(f"[INFO] Running cellHarmony-differential for {case_label} vs {control_label}")
    store.append_log(
        job_id,
        (
            "[params] differential "
            f"modality={modality} "
            f"population_col={population_col} "
            f"sample_field={sample_field or '<auto>'} "
            f"comparison_type={comparison_type} "
            f"group1={group1_samples} group2={group2_samples}"
        ),
    )

    if modality == "cell_communication":
        # Worker processes do not inherit the browser's request-local layer.
        # Use the explicitly posted population field to choose branch scores.
        if meta.get("cell_state_layers"):
            from ..webapp.state_layers import apply_layer
            meta = apply_layer(meta, population_col)
        return _run_cell_communication_differential(
            job_id=job_id,
            store=store,
            meta=meta,
            run_root=run_root,
            deg_dir=deg_dir,
            comparison_tag=comparison_tag,
            case_label=case_label,
            control_label=control_label,
            group1_samples=group1_samples,
            group2_samples=group2_samples,
            sample_field=sample_field,
            population_col=population_col,
            comparison_type=comparison_type,
        )

    # Read annotations first; select capped cells before loading expression buffers.
    adata = _read_differential_h5ad(combined_h5ad, disk_backed=True)
    from ..disk_differential import root_and_rows, bind_broadcast_profiles, read_rows
    if modality in {'metabolite', 'lipid'} and root_and_rows(adata) is not None and 'broadcast_profiles' not in adata.uns:
        # Existing jobs also have the compact sample/state predictions. Reuse
        # them after checking feature order, row mapping and sampled cell values.
        profile_path = (meta.get('modality_artifacts', {}).get(modality) or {}).get('pseudobulk_h5ad')
        if profile_path and Path(profile_path).exists():
            profiles = _read_differential_h5ad(profile_path)
            if profiles.var_names.equals(adata.var_names):
                codes = profiles.obs_names.get_indexer(_pseudobulk_group_key(adata.obs, population_col)).astype(np.int32)
                values = np.asarray(profiles.X, dtype=np.float32)
                if np.all(codes >= 0):
                    checked = np.unique(np.linspace(0, adata.n_obs - 1, min(1024, adata.n_obs), dtype=int))
                    if np.array_equal(read_rows(adata.X, checked), values[codes[checked]]):
                        adata.uns['broadcast_profiles'] = values
                        adata.uns['broadcast_profile_codes'] = codes
                        bind_broadcast_profiles(adata)
            del profiles
    if population_col not in adata.obs.columns:
        raise ValueError(f"'{population_col}' is not present in the aligned AnnData observations.")

    if sample_field and sample_field in adata.obs.columns:
        sample_col = sample_field
        available_values = set(adata.obs[sample_col].astype(str))
        missing = sorted((set(group1_samples) | set(group2_samples)) - available_values)
        if missing:
            preview = ", ".join(sorted(available_values)[:10])
            suffix = ", …" if len(available_values) > 10 else ""
            raise ValueError(
                f"Selected group values were not found in obs['{sample_col}']: {', '.join(missing)} "
                f"(available values include: {preview}{suffix})"
            )
        resolved_group1 = group1_samples
        resolved_group2 = group2_samples
    else:
        sample_col, resolved_samples = _resolve_samples_for_adata(
            adata,
            meta,
            group1_samples + group2_samples,
        )
        resolved_group1 = [resolved_samples[sample] for sample in group1_samples]
        resolved_group2 = [resolved_samples[sample] for sample in group2_samples]
    sample_values = adata.obs[sample_col].astype(str)
    print(
        f"[INFO] Differential sample matching uses obs['{sample_col}'] with "
        f"group1={resolved_group1} and group2={resolved_group2}"
    )
    store.append_log(
        job_id,
        (
            "[params] differential_resolved_groups "
            f"sample_col={sample_col} "
            f"resolved_group1={resolved_group1} resolved_group2={resolved_group2}"
        ),
    )

    subset_mask = sample_values.isin(resolved_group1 + resolved_group2)
    if int(np.asarray(subset_mask).sum()) == 0:
        raise ValueError("No cells were found for the selected sample groups.")
    web_group_col = "__cellharmony_web_group__"
    sample_values = adata.obs[sample_col].astype(str)
    adata.obs[web_group_col] = np.where(sample_values.isin(resolved_group1), case_label, control_label)
    # Cell abundance must count all selected cells, independent of DE sampling.
    frequency_adata = ad.AnnData(obs=adata.obs.loc[subset_mask, [population_col, web_group_col]].copy())
    already_pseudobulk = str(adata.uns.get("pseudobulk_method", "")) == "pseudobulk"
    limit = int(config.get("max_cells_per_state_sample", 500))
    if not 1 <= limit <= 500:
        raise ValueError("scALABLE differential cell limit must be between 1 and 500.")
    from ..differential_sampling import needs_cap, web_assignment_scores
    scores, score_sources = None, []
    selection_method, selection_metric = None, None
    use_all_existing = (meta.get("analysis_mode") == "existing")
    capped = not use_all_existing and not already_pseudobulk and needs_cap(adata.obs, population_col, sample_col,
                                                 resolved_group1 + resolved_group2, limit)
    if capped:
        scores, score_sources, selection_method, selection_metric = web_assignment_scores(meta, adata.obs_names)
    rows = _sample_differential_cells(adata.obs, population_col, sample_col,
                                      resolved_group1 + resolved_group2, limit, scores) if not already_pseudobulk and not use_all_existing else np.flatnonzero(subset_mask)
    if use_all_existing and not already_pseudobulk:
        rows = rows[np.argsort(adata.obs_names[rows].astype(str), kind="stable")]
    before = int(np.asarray(subset_mask).sum())
    cell_selection = {"method": "all_existing_cells" if use_all_existing else selection_method if capped else
                      "precomputed_pseudobulk_no_cell_selection" if already_pseudobulk else "all_cells_within_cap",
                      "metric": selection_metric,
                      "tie_breaker": "cell_barcode_ascending", "analysis_order": "cell_barcode_ascending" if not already_pseudobulk else "stored",
                      "max_cells_per_state_sample": limit, "available": before, "selected": len(rows),
                      "sample_col": sample_col, "population_col": population_col, "score_sources": score_sources}
    selection_table = adata.obs.iloc[rows][[population_col, sample_col]].copy()
    if scores is not None:
        selection_table["selection_score"] = scores.reindex(selection_table.index.astype(str)).to_numpy()
    selection_path = run_root / "selected_cells.tsv"
    selection_table.to_csv(selection_path, sep="\t", index_label="CellBarcode")
    from ..analysis_record import file_identity, record_effective
    cell_selection["selected_cells"] = file_identity(selection_path)
    record_effective(store, job_id, f"differential:{run_id}", cell_selection=cell_selection)
    store.append_log(job_id, "[params] differential_sampling " + json.dumps(cell_selection, sort_keys=True))
    handle = getattr(adata, '_analysis_h5_handle', None)
    if len(rows) != adata.n_obs or not np.array_equal(rows, np.arange(adata.n_obs)):
        adata = adata[rows] if root_and_rows(adata) is not None else adata[rows].copy()
    materialized = _materialize_differential_selection(adata, modality)
    if materialized is not adata:
        if handle is not None:
            handle.close()
        adata = materialized
    make_pseudobulk = (comparison_type == "pseudobulk") and not already_pseudobulk
    de_params = _differential_runtime_params(modality, comparison_type)
    from ..imputed_scale import uses_imputed_scale, fold_convention
    if uses_imputed_scale(adata):
        # Gate both selectors before aggregation/testing; bare log2 metadata
        # cannot establish a scientifically defensible abundance inverse.
        convention = fold_convention(adata)
        (run_root / "prediction_scale_audit.json").write_text(json.dumps(convention, indent=2) + "\n")
        store.append_log(job_id, "[params] imputed_fold " + json.dumps(convention, sort_keys=True))

    if make_pseudobulk:
        pseudobulk_dir = run_root / "pseudobulk"
        pseudobulk_dir.mkdir(parents=True, exist_ok=True)
        _update_differential_state(
            store,
            job_id,
            message="Computing pseudobulk profiles across aligned cell states.",
            progress=30,
        )
        store.append_log(
            job_id,
            (
                "[params] pseudobulk "
                f"population_col={population_col} sample_col={sample_col} "
                f"covariate_col={web_group_col} min_cells=10"
            ),
        )
        from ..imputed_pseudobulk import IMPUTED_MODALITIES, aggregate_imputed_predictions
        if modality in IMPUTED_MODALITIES:
            adata, aggregation_audit = aggregate_imputed_predictions(
                adata, population_col=population_col, sample_col=sample_col,
                covariate_col=web_group_col, min_cells=10)
            pb_h5ad = pseudobulk_dir / f"{modality}_mean_existing_predictions.h5ad"
            approx_mod.ensure_h5ad_compat_for_write(adata)
            adata.write_h5ad(pb_h5ad, compression="lzf")
            (pseudobulk_dir / "aggregation_audit.json").write_text(json.dumps(aggregation_audit, indent=2) + "\n")
            store.append_log(job_id, "[params] imputed_pseudobulk statistic=mean_existing_linear_predictions feature_panel_total_normalized=False model_recomputed=False")
        else:
            _, pb_h5ad = cellHarmony_differential.compute_pseudobulk_per_population(
                adata, population_col=population_col, sample_col=sample_col,
                covariate_col=web_group_col, min_cells=10, outdir=str(pseudobulk_dir))
            adata = ad.read_h5ad(pb_h5ad)

    _update_differential_state(
        store,
        job_id,
        message="Computing differential expression across aligned cell states.",
        progress=35,
    )
    store.append_log(
        job_id,
        (
            "[params] differential_expression "
            f"population_col={population_col} covariate_col={web_group_col} "
            f"case_label={case_label} control_label={control_label} "
            f"method={de_params['method']} alpha={de_params['alpha']} fc_thresh={de_params['fc_thresh']} "
            f"min_cells_per_group={de_params['min_cells_per_group']} "
            f"use_rawp={de_params['use_rawp']}"
        ),
    )
    actual_test = ("limma_like_moderated_t" if "pseudobulk" in str(adata.uns.get("pseudobulk_method", ""))
                   else str(de_params["method"]))
    from ..analysis_record import record_effective
    record_effective(store, job_id, f"differential:{run_id}", actual_population_test=actual_test)
    store.append_log(job_id, f"[params] differential_dispatch actual_population_test={actual_test} "
                     f"pseudobulk_method={adata.uns.get('pseudobulk_method', 'none')}")
    de_store = cellHarmony_differential.run_de_for_comparisons(
        adata=adata,
        population_col=population_col,
        covariate_col=web_group_col,
        case_label=case_label,
        control_label=control_label,
        method=str(de_params["method"]),
        alpha=float(de_params["alpha"]),
        fc_thresh=float(de_params["fc_thresh"]),
        min_cells_per_group=int(de_params["min_cells_per_group"]),
        use_rawp=bool(de_params["use_rawp"]),
        progress_callback=None,
        stage_callback=_differential_de_progress(store, job_id, modality),
    )
    pop_order = cellHarmony_differential._extract_lineage_order(adata, population_col)
    if not pop_order:
        detailed = de_store.get("detailed_deg")
        if detailed is not None and "population_or_pattern" in detailed.columns:
            pop_order = sorted(detailed["population_or_pattern"].astype(str).unique().tolist())
        else:
            pop_order = []

    cellfreq_outputs = cellHarmony_differential._write_cell_frequency_plots(
        adata=frequency_adata,
        population_col=population_col,
        covariate_col=web_group_col,
        conditions=[control_label, case_label],
        outdir=str(cellfreq_dir),
        comparison_label=f"{case_label} vs {control_label}",
        comparison_prefix=comparison_tag,
        pop_order=pop_order,
    ) or {}

    _update_differential_state(
        store,
        job_id,
        message=(
            "Building GO-enriched cellHarmony heatmap."
            if bool(modality_info.get("supports_differential_go"))
            else "Building cellHarmony heatmap."
        ),
        progress=60,
    )
    goelite_payload = None
    if bool(modality_info.get("supports_differential_go")):
        store.append_log(
            job_id,
            (
                "[params] enrichment_heatmap "
                f"population_col={population_col} heatmap_fc_thresh=1.2 "
                f"go_species={meta.get('species')} comparison_tag={comparison_tag}"
            ),
        )
        background_genes = adata.var_names.astype(str)
        if "gene_symbols" in adata.var.columns:
            background_genes = adata.var["gene_symbols"].astype(str)
        elif "features" in adata.var.columns:
            background_genes = adata.var["features"].astype(str)

        goelite_payload = cellHarmony_differential.run_goelite_for_clusters(
            de_store=de_store,
            background_genes=background_genes,
            outdir=str(goelite_dir),
            comparison_tag=comparison_tag,
            species=meta.get("species"),
        )
        if goelite_payload and goelite_payload.get("runner") and goelite_payload.get("prepared"):
            cellHarmony_differential.run_goelite_for_clusters_directional(
                de_store=de_store,
                background_genes=background_genes,
                outdir=str(goelite_dir / "up-regulated"),
                comparison_tag=f"{comparison_tag}_up",
                species=meta.get("species"),
                direction="up",
                runner=goelite_payload["runner"],
                prepared=goelite_payload["prepared"],
            )
            cellHarmony_differential.run_goelite_for_clusters_directional(
                de_store=de_store,
                background_genes=background_genes,
                outdir=str(goelite_dir / "down-regulated"),
                comparison_tag=f"{comparison_tag}_down",
                species=meta.get("species"),
                direction="down",
                runner=goelite_payload["runner"],
                prepared=goelite_payload["prepared"],
            )
    else:
        store.append_log(job_id, f"Skipping GO term enrichment for modality '{modality}'.")
    show_go_terms = bool(goelite_payload and goelite_payload.get("results") is not None and not goelite_payload["results"].empty)

    heatmap_pdf_name = f"heatmap_{comparison_tag}_by_{population_col}.pdf"
    heatmap_tsv_name = f"heatmap_{comparison_tag}_by_{population_col}.tsv"
    heatmap_pdf, heatmap_tsv = cellHarmony_differential.build_fixed_order_heatmap(
        de_store,
        str(heatmap_dir),
        population_col,
        1.2,
        heatmap_png=heatmap_pdf_name,
        heatmap_tsv=heatmap_tsv_name,
        goelite_payload=goelite_payload,
        show_go_terms=show_go_terms,
    )
    heatmap_pdf = Path(heatmap_pdf) if heatmap_pdf else None
    heatmap_png = heatmap_pdf.with_suffix(".png") if heatmap_pdf else None
    heatmap_tsv = Path(heatmap_tsv) if heatmap_tsv else None
    heatmap_svg = heatmap_pdf.with_suffix(".svg") if heatmap_pdf else None

    detailed_deg = de_store.get("detailed_deg", pd.DataFrame())
    summary_deg = de_store.get("summary_per_population", pd.DataFrame())
    assigned_deg = de_store.get("assigned_groups", pd.DataFrame())
    pooled_deg = de_store.get("pooled_overall")
    coreg_deg = de_store.get("coreg_pooled")
    # The differential shows CELL STATE results only. A pooled whole-sample test answers
    # a different question, and substituting it here put `Pooled overall` in the
    # population selector as though it were a cell state: the network view then had no
    # population to draw and reported a missing modality instead of a missing result.
    # An empty per-state table is now reported as what it is.
    if detailed_deg is not None and detailed_deg.empty:
        store.append_log(
            job_id,
            "No cell state produced a differential result for this comparison. "
            "The per-cell-state table is empty, so nothing is shown rather than a "
            "pooled whole-sample result in its place.")

    deg_artifacts: Dict[str, Path] = {}
    named_tables = {
        f"DEG_detailed_{comparison_tag}.tsv": detailed_deg,
        f"DEG_summary_{comparison_tag}.tsv": summary_deg,
        f"DEG_assigned_groups_{comparison_tag}.tsv": assigned_deg,
    }
    for filename, frame in named_tables.items():
        if frame is None or frame.empty:
            continue
        path = deg_dir / filename
        frame.to_csv(path, sep="\t", index=False)
        deg_artifacts[path.stem] = path
        print(f"[INFO] Wrote {path}")
    if pooled_deg is not None and not pooled_deg.empty:
        path = deg_dir / f"DEG_pooled_overall_{comparison_tag}.tsv"
        pooled_deg.to_csv(path, sep="\t")
        deg_artifacts[path.stem] = path
        print(f"[INFO] Wrote {path}")
    if coreg_deg is not None and not coreg_deg.empty:
        path = deg_dir / f"DEG_coreg_pooled_{comparison_tag}.tsv"
        coreg_deg.to_csv(path, sep="\t", index=False)
        deg_artifacts[path.stem] = path
        print(f"[INFO] Wrote {path}")
    # The complete gene x cell-state fold matrix. Every gene has a measured fold in
    # every cell state, significant or not; the detailed table holds only the genes
    # that passed the filters, so the viewer heatmap needs this file to colour a row
    # across the states where the gene was not called.
    fold_matrix_path = None
    fold_matrix = de_store.get("fold_matrix")
    if fold_matrix is not None and not fold_matrix.empty:
        fold_matrix_path = deg_dir / f"DEG_fold_matrix_{comparison_tag}.tsv"
        fold_matrix.to_csv(fold_matrix_path, sep="\t")
        deg_artifacts[fold_matrix_path.stem] = fold_matrix_path
        print(f"[INFO] Wrote {fold_matrix_path} "
              f"({fold_matrix.shape[0]} features x {fold_matrix.shape[1]} cell states)")
    else:
        print("[WARN] de_store carries no fold_matrix; the viewer heatmap falls back to "
              "the heatmap TSV and then to the significant-only detailed table.")
    differential_h5ad_path = deg_dir / f"differentials_only_{comparison_tag}.h5ad"
    cellHarmony_differential.write_differentials_only_h5ad(adata, de_store, str(differential_h5ad_path))

    _update_differential_state(
        store,
        job_id,
        message=(
            "Rendering interaction networks for aligned cell states."
            if bool(modality_info.get("supports_differential_network"))
            else "Finalizing differential outputs."
        ),
        progress=80,
    )
    networks: List[Dict[str, str]] = []
    interactions_df = None
    if bool(modality_info.get("supports_differential_network")):
        store.append_log(
            job_id,
            f"[params] interaction_networks source=NetPerspective grn_species={meta.get('species')} max_genes=None pval_column=fdr_or_pval"
        )
        try:
            interactions_df = NetPerspective.load_interaction_data(species=meta.get("species"))
        except Exception as exc:
            interactions_df = None
            print(f"[WARN] Interaction network export skipped: {exc}")
    else:
        store.append_log(job_id, f"Skipping interaction network export for modality '{modality}'.")

    if interactions_df is not None and detailed_deg is not None and not detailed_deg.empty:
        used_ids: set[str] = set()
        for index, (population, pop_df) in enumerate(detailed_deg.groupby("population"), start=1):
            stats_df = pop_df.copy().reset_index(drop=True)
            stats_df["gene"] = stats_df["gene"].astype(str)
            stats_df["log2fc"] = pd.to_numeric(stats_df.get("log2fc"), errors="coerce")
            keep_columns = [col for col in ("gene", "log2fc", "fdr", "pval") if col in stats_df.columns]
            selected = (
                stats_df.loc[:, keep_columns]
                .dropna(subset=["gene", "log2fc"])
                .drop_duplicates(subset=["gene"])
            )
            if selected.empty or selected["gene"].nunique() < 2:
                continue
            network_id = NetPerspective.safe_component(str(population), fallback=f"network_{index}")
            if network_id in used_ids:
                network_id = f"{network_id}_{index}"
            used_ids.add(network_id)
            output_prefix = network_dir / network_id
            try:
                pdf_path, png_path, tsv_path = NetPerspective.generate_network_for_genes(
                    selected,
                    interactions_df,
                    str(output_prefix),
                    gene_column="gene",
                    fold_change_column="log2fc",
                    pval_column="fdr" if "fdr" in selected.columns else ("pval" if "pval" in selected.columns else None),
                    max_genes=None,
                )
            except NetPerspective.NetworkGenerationError as exc:
                print(f"[WARN] No interaction edges found for {population}; skipping network plot. {exc}")
                continue
            except ImportError as exc:
                print(f"[WARN] Interaction network export disabled: {exc}")
                break
            networks.append(
                {
                    "id": network_id,
                    "population": str(population),
                    "pdf": pdf_path,
                    "png": png_path,
                    "tsv": tsv_path,
                }
            )

    manifest = {
        "run_id": run_id,
        "modality": modality,
        "feature_label": modality_info.get("feature_label"),
        "population_col": population_col,
        "case_label": case_label,
        "control_label": control_label,
        "group1_samples": group1_samples,
        "group2_samples": group2_samples,
        "comparison_type": comparison_type,
        "go_terms_included": show_go_terms,
        "network_count": len(networks),
        "cell_selection": cell_selection,
    }
    write_run_provenance(run_root, meta.get("model_versions", {}), application="scALABLE-differential")
    manifest["model_version_ids"] = {key: record["model_version_id"]
                                     for key, record in meta.get("model_versions", {}).items()}
    manifest_path = run_root / "manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")

    archive_path = run_root.parent / f"{run_root.name}.zip"
    _write_zip_archive(run_root, archive_path)
    print(f"[INFO] Wrote differential results archive: {archive_path}")

    differential_artifacts: Dict[str, Path] = {
        "archive": archive_path,
        "manifest": manifest_path,
        "differentials_only_h5ad": differential_h5ad_path,
        "selected_cells": selection_path,
    }
    if heatmap_pdf is not None:
        differential_artifacts["heatmap_pdf"] = heatmap_pdf
    if heatmap_png is not None:
        differential_artifacts["heatmap_png"] = heatmap_png
    if heatmap_svg is not None:
        differential_artifacts["heatmap_svg"] = heatmap_svg
    if heatmap_tsv is not None:
        differential_artifacts["heatmap_tsv"] = heatmap_tsv
    if fold_matrix_path is not None:
        differential_artifacts["fold_matrix_tsv"] = fold_matrix_path
    goelite_tsv = goelite_dir / f"GOElite_{NetPerspective.safe_component(comparison_tag)}.tsv"
    if goelite_tsv.exists():
        differential_artifacts["goelite_tsv"] = goelite_tsv
    for key, path_str in cellfreq_outputs.items():
        differential_artifacts[f"cell_frequency_{key}"] = Path(path_str)
    differential_artifacts.update(deg_artifacts)

    _update_differential_state(
        store,
        job_id,
        run_id=run_id,
        comparison_tag=comparison_tag,
        case_label=case_label,
        control_label=control_label,
        config={
            "modality": modality,
            "population_col": population_col,
            "sample_field": sample_col,
            "group1_samples": group1_samples,
            "group2_samples": group2_samples,
            "comparison_type": comparison_type,
        },
        artifacts={key: str(path) for key, path in differential_artifacts.items()},
        networks=networks,
        go_terms_included=show_go_terms,
        feature_label=str(modality_info.get("feature_label") or "gene"),
        message="cellHarmony-differential finished.",
        progress=95,
    )
    return {
        "artifacts": differential_artifacts,
        "networks": networks,
        "run_id": run_id,
        "go_terms_included": show_go_terms,
        "modality": modality,
    }

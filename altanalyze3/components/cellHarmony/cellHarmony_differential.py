#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
cellHarmony_differential.py

Accessory pipeline for cellHarmony h5ad outputs.

Functions:
  - load_and_merge_covariates(...)
  - compute_pseudobulk_per_population(...)
  - run_de_for_comparisons(...)
  - summarize_global_local_coreg(...)
  - build_fixed_order_heatmap(...)
  - run_goelite_for_clusters(...)
  - write_differentials_only_h5ad(...)
  - main() with CLI

Notes:
  - Requires: scanpy, anndata, numpy, pandas, matplotlib
  - Optional: rpy2 (not used by default). We default to Scanpy methods.
"""

import os
import sys
import glob
import json
import textwrap
import math
import logging
import argparse
import datetime
import collections
from collections import Counter
from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import scipy.sparse as sps
from tqdm import tqdm

logging.getLogger("fontTools").setLevel(logging.WARNING)
logging.getLogger("fontTools.subset").setLevel(logging.WARNING)
for _name in ("anndata", "anndata._core.anndata"):
    _logger = logging.getLogger(_name)
    _logger.setLevel(logging.ERROR)
    _logger.propagate = False
    
sys.path.insert(1, os.path.join(sys.path[0], '..'))

from altanalyze3.components.visualization import NetPerspective
from altanalyze3.components.goelite.resources import prepare_species_resources
from altanalyze3.components.goelite.runner import GOEliteRunner, EnrichmentSettings
from altanalyze3.components.goelite.plotting import write_goelite_scatter_pdf

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import warnings
warnings.filterwarnings("ignore", message="Variable names are not unique. To make them unique, call `.var_names_make_unique`.")
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning, message=".*invalid value encountered in log2.*")

plt.rcParams['axes.linewidth'] = 0.5
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['figure.facecolor'] = 'white'

diagnostic_report = False
# ------------------------------- Utilities -------------------------------- #

class Tee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for stream in self.streams:
            stream.write(data)
        return len(data)

    def flush(self):
        for stream in self.streams:
            stream.flush()

    @property
    def encoding(self):
        for stream in self.streams:
            if hasattr(stream, "encoding"):
                return stream.encoding
        return "utf-8"

def _assert_no_multiindex(df, name):
    if isinstance(df.index, pd.MultiIndex):
        raise ValueError("{} has a MultiIndex index which is unsupported. Please flatten indices.".format(name))
    if isinstance(df.columns, pd.MultiIndex):
        raise ValueError("{} has a MultiIndex columns which is unsupported. Please flatten columns.".format(name))

def _ensure_numeric_matrix(x):
    if sps.issparse(x):
        return x
    if isinstance(x, np.ndarray):
        return x
    # Convert to array
    try:
        arr = np.asarray(x)
    except Exception as e:
        raise ValueError("Failed to convert matrix to ndarray: {}".format(e))
    return arr

def _suppress_fonttools_logs():
    """Reduce noisy fontTools subset logging emitted during vector export."""
    for name in ("fontTools", "fontTools.subset"):
        logger = logging.getLogger(name)
        logger.setLevel(logging.ERROR)
        logger.propagate = False
        logger.disabled = True

def _is_categorical_series(s):
    return pd.api.types.is_categorical_dtype(s)

def _ordered_categories_from_obs(obs, col):
    # Use categorical order if present, else first-appearance order
    s = obs[col].astype(str)
    if _is_categorical_series(obs[col]):
        cats = list(obs[col].cat.categories)
        return cats
    seen = []
    for v in s:
        if v not in seen:
            seen.append(v)
    return seen

def _validate_lineage_order_candidates(candidate_order, population_labels, population_col):
    """
    Ensure lineage_order pulled from adata.uns matches the population labels used for DE.
    Returns the sanitized candidate_order list if valid, otherwise raises ValueError.
    The candidate may contain extra labels from the same annotation space, but it must
    contain every population currently used for DE. Partial overlaps from another
    annotation system should be rejected.
    """
    raw_list = [str(x) for x in list(candidate_order)]
    expected = [str(x) for x in population_labels]

    print(f"[DEBUG] Validating lineage_order for '{population_col}': candidate={raw_list}")
    print(f"[DEBUG] Expected population labels: {expected}")

    filtered: List[str] = []
    seen = set()
    for entry in raw_list:
        if entry in seen:
            continue
        seen.add(entry)
        filtered.append(entry)

    missing = [name for name in expected if name not in filtered]
    unexpected = [name for name in filtered if name not in expected]

    if missing:
        print(f"[INFO] lineage_order missing {len(missing)} populations (e.g. {missing[:5]})")
    if unexpected:
        print(f"[INFO] lineage_order contains {len(unexpected)} populations not present in DE (e.g. {unexpected[:5]}); ignoring them.")

    if missing:
        raise ValueError(
            f"lineage_order for '{population_col}' does not fully cover the DE populations; "
            f"missing {len(missing)} values"
        )

    filtered = [name for name in filtered if name in expected]

    return filtered

def _extract_lineage_order(adata, population_col):
    """
    Attempt to extract and validate lineage_order from adata.uns against population_col.
    Returns a list if validation succeeds, otherwise None (with warning already printed).
    """
    if not hasattr(adata, "uns") or "lineage_order" not in adata.uns:
        return None

    try:
        populations = _ordered_categories_from_obs(adata.obs, population_col)
    except KeyError:
        print(f"[WARN] Cannot validate lineage_order: obs missing '{population_col}'.")
        return None

    try:
        return _validate_lineage_order_candidates(adata.uns["lineage_order"], populations, population_col)
    except ValueError as exc:
        print(f"[WARN] Ignoring lineage_order for '{population_col}': {exc}")
        return None
    except Exception as exc:
        print(f"[WARN] Failed to parse lineage_order for '{population_col}': {exc}")
        return None

def _pattern_to_label(pattern, populations):
    """
    Convert a list of -1/0/1 values to a descriptive string, e.g.:
    [0, -1, 1] -> 'Pop2__down--Pop3__up'
    """
    labels = []
    for val, pop_name in zip(pattern, populations):
        if val == 1:
            labels.append(f"{pop_name}__up")
        elif val == -1:
            labels.append(f"{pop_name}__down")
    return "--".join(labels) if labels else "none"

def _ln_to_log2(v):
    # Scanpy logfoldchanges are in natural log when applicable; convert to log2 safely.
    return np.array(v, dtype=float) / np.log(2.0)

def _bh_fdr(pvals):
    # Benjamini-Hochberg FDR for a 1D array-like
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = np.empty(n, dtype=float)
    ranked[order] = np.arange(1, n + 1, dtype=float)
    fdr = p * (n / ranked)
    # enforce monotonicity
    fdr_sorted = np.minimum.accumulate(fdr[order][::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.minimum(fdr_sorted, 1.0)
    return out

# --------------------------- Step 1: covariates ---------------------------- #

def load_and_merge_covariates(h5ad_path, covariate_tsv, library_col, sample_col, covariate_col):
    """
    Load an AnnData object and merge external covariate metadata by library or sample.
    Accepts either:
      1) library_col, sample_col, covariate_col
      2) sample_col, covariate_col
    Ensures .obs_names remain string-based after merge (fixes AnnData indexing errors).
    """
    import os, sys, pandas as pd, anndata as ad

    # --- Validate inputs ---
    if not os.path.exists(h5ad_path):
        print(f"[ERROR] Input h5ad not found: {h5ad_path}", file=sys.stderr)
        sys.exit(1)
    if not os.path.exists(covariate_tsv):
        print(f"[ERROR] Covariate TSV not found: {covariate_tsv}", file=sys.stderr)
        sys.exit(1)

    # --- Load AnnData and enforce string-based obs_names ---
    adata = ad.read_h5ad(h5ad_path)
    if isinstance(adata.obs.index, pd.RangeIndex) or adata.obs.index.dtype != object:
        adata.obs.index = adata.obs.index.map(str)
    if not isinstance(adata.obs.index[0], str):
        adata.obs.index = adata.obs.index.astype(str)
    adata.obs_names = pd.Index(adata.obs.index, dtype=object)

    # --- Load and validate covariate table ---
    cov = pd.read_csv(covariate_tsv, sep="\t")
    _assert_no_multiindex(cov, "covariate table")

    obs = adata.obs.copy()
    merge_cols = None

    has_three_col_format = all(col in cov.columns for col in [library_col, sample_col, covariate_col])
    has_two_col_format = all(col in cov.columns for col in [sample_col, covariate_col])

    if has_three_col_format:
        if library_col not in obs.columns:
            print(f"[ERROR] '{library_col}' not found in adata.obs", file=sys.stderr)
            sys.exit(1)
        obs[library_col] = obs[library_col].astype(str)
        cov[library_col] = cov[library_col].astype(str)
        merge_cols = [library_col, sample_col, covariate_col]
        merge_key = library_col
        print(f"[INFO] Merging covariates using three-column format on '{library_col}'.")
    elif has_two_col_format:
        if sample_col not in obs.columns:
            print(
                f"[ERROR] Covariate file provides only '{sample_col}' and '{covariate_col}', "
                f"but '{sample_col}' is not present in adata.obs",
                file=sys.stderr,
            )
            sys.exit(1)
        obs[sample_col] = obs[sample_col].astype(str)
        cov[sample_col] = cov[sample_col].astype(str)
        merge_cols = [sample_col, covariate_col]
        merge_key = sample_col
        print(f"[INFO] Merging covariates using two-column format on '{sample_col}'.")
    else:
        print(
            f"[ERROR] Covariate file must contain either "
            f"('{sample_col}', '{covariate_col}') or "
            f"('{library_col}', '{sample_col}', '{covariate_col}')",
            file=sys.stderr,
        )
        sys.exit(1)

    # --- Merge covariates and restore original cell index ---
    merged = obs.merge(
        cov[merge_cols].drop_duplicates(),
        on=merge_key,
        how="left"
    )
    # critical fix: restore cell barcodes as index after merge
    merged.index = adata.obs_names.astype(str)

    # --- Warn on missing covariate/sample data ---
    if merged[[sample_col, covariate_col]].isna().any().any():
        n_missing = merged[[sample_col, covariate_col]].isna().any(axis=1).sum()
        print(f"[WARN] {n_missing} cells have missing covariate/sample after merge.")

    adata.obs = merged
    return adata


def load_h5ad_for_perturb_screen(h5ad_path):
    """Load AnnData without external covariate merging for perturbation screens."""
    if not os.path.exists(h5ad_path):
        print(f"[ERROR] Input h5ad not found: {h5ad_path}", file=sys.stderr)
        sys.exit(1)
    adata = ad.read_h5ad(h5ad_path)
    if isinstance(adata.obs.index, pd.RangeIndex) or adata.obs.index.dtype != object:
        adata.obs.index = adata.obs.index.map(str)
    if adata.obs.shape[0] and not isinstance(adata.obs.index[0], str):
        adata.obs.index = adata.obs.index.astype(str)
    adata.obs_names = pd.Index(adata.obs.index, dtype=object)
    return adata


def _collapse_gene_identifiers(var_df):
    if "gene_symbols" in var_df.columns:
        return var_df["gene_symbols"].astype(str)
    if "features" in var_df.columns:
        return var_df["features"].astype(str)
    return pd.Index(var_df.index.astype(str))


def compute_bootstrapped_perturb_metacells(
    adata,
    population_col,
    perturb_target_col,
    min_cells_per_group,
    cells_per_metacell=10,
    metacell_replicates=50,
    random_state=0,
    outdir=None,
):
    """
    Create bootstrapped perturbation metacells for each (cell type, perturb target) pair.

    Each replicate samples `cells_per_metacell` cells with replacement and sums counts.
    Eligible groups are determined by the original single-cell count per tuple, using
    `min_cells_per_group` before metacell creation.
    """
    if population_col not in adata.obs.columns:
        raise ValueError(f"'{population_col}' not found in adata.obs")
    if perturb_target_col not in adata.obs.columns:
        raise ValueError(f"'{perturb_target_col}' not found in adata.obs")

    use_counts = "counts" in adata.layers
    if use_counts:
        print("[INFO] Using adata.layers['counts'] for perturbation metacell bootstrapping.")
        matrix = adata.layers["counts"]
    else:
        print("[WARN] No counts layer found; using adata.X for perturbation metacell bootstrapping.")
        matrix = adata.X
    matrix = _ensure_numeric_matrix(matrix)

    obs = adata.obs[[population_col, perturb_target_col]].astype(str).copy()
    obs["tuple_key"] = obs[population_col] + "|" + obs[perturb_target_col]
    tuple_counts = obs["tuple_key"].value_counts()
    eligible_keys = tuple_counts[tuple_counts >= int(min_cells_per_group)].index.tolist()
    print(
        "[INFO] Eligible perturbation groups: {} (min_cells_per_group={})".format(
            len(eligible_keys), int(min_cells_per_group)
        )
    )

    if len(eligible_keys) == 0:
        raise ValueError("No perturbation groups passed the original-cell threshold for bootstrapped metacell generation.")

    rng = np.random.default_rng(int(random_state))
    log_rows = []
    linear_rows = []
    metacell_obs = []
    summary_rows = []

    for tuple_key in eligible_keys:
        pop_name, perturb_name = tuple_key.split("|", 1)
        cell_idx = np.flatnonzero(obs["tuple_key"].values == tuple_key)
        n_source_cells = int(cell_idx.size)
        if n_source_cells < int(min_cells_per_group):
            continue

        summary_rows.append(
            {
                population_col: str(pop_name),
                perturb_target_col: str(perturb_name),
                "source_cell_count": n_source_cells,
                "eligible": True,
                "boot_cells_per_metacell": int(cells_per_metacell),
                "boot_replicates": int(metacell_replicates),
            }
        )

        for replicate_idx in range(int(metacell_replicates)):
            chosen = rng.choice(cell_idx, size=int(cells_per_metacell), replace=True)
            if sps.issparse(matrix):
                summed = np.asarray(matrix[chosen].sum(axis=0)).ravel()
            else:
                summed = np.asarray(matrix[chosen]).sum(axis=0)

            total = float(np.sum(summed))
            if total <= 0.0:
                cptt = np.zeros_like(summed, dtype=float)
            else:
                cptt = (summed / total) * 1.0e4
            log_cptt = np.log2(cptt + 1.0)

            metacell_id = f"{NetPerspective.safe_component(pop_name)}__{NetPerspective.safe_component(perturb_name)}__boot{replicate_idx + 1:03d}"
            log_rows.append(log_cptt)
            linear_rows.append(cptt)
            metacell_obs.append(
                {
                    "GroupID": metacell_id,
                    population_col: str(pop_name),
                    "Population": str(pop_name),
                    perturb_target_col: str(perturb_name),
                    "Sample": f"{perturb_name}__boot{replicate_idx + 1:03d}",
                    "bootstrap_replicate": int(replicate_idx + 1),
                    "source_cell_count": n_source_cells,
                    "boot_cells_per_metacell": int(cells_per_metacell),
                }
            )

    if len(log_rows) == 0:
        raise ValueError("No perturbation metacells were generated after filtering.")

    log_matrix = np.vstack(log_rows)
    linear_matrix = np.vstack(linear_rows)
    pb_obs = pd.DataFrame(metacell_obs).set_index("GroupID")

    var = adata.var.copy()
    collapsed_ids = _collapse_gene_identifiers(var)
    var = var.copy()
    var.index = pd.Index(collapsed_ids.astype(str), dtype=object)

    pb_adata = ad.AnnData(X=log_matrix, obs=pb_obs, var=var)
    pb_adata.layers["counts"] = np.asarray(linear_matrix, dtype=float)
    pb_adata.uns["pseudobulk_method"] = "pseudobulk_perturb_bootstrap"
    pb_adata.uns["perturb_screen"] = {
        "enabled": True,
        "perturb_target_col": str(perturb_target_col),
        "population_col": str(population_col),
        "min_cells_per_group": int(min_cells_per_group),
        "cells_per_metacell": int(cells_per_metacell),
        "metacell_replicates": int(metacell_replicates),
        "random_state": int(random_state),
    }
    pb_adata.uns["log1p"] = {"base": 2.0}
    lineage_order = _extract_lineage_order(adata, population_col)
    if lineage_order is not None:
        pb_adata.uns["lineage_order"] = lineage_order

    summary_df = pd.DataFrame(summary_rows)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        summary_path = os.path.join(outdir, f"perturb_bootstrap_summary_by_{population_col}_and_{perturb_target_col}.tsv")
        h5ad_path = os.path.join(outdir, f"perturb_bootstrap_metacells_by_{population_col}_and_{perturb_target_col}.h5ad")
        summary_df.to_csv(summary_path, sep="\t", index=False)
        pb_adata.write(h5ad_path)
        print(f"[INFO] Wrote perturbation metacell summary: {summary_path}")
        print(f"[INFO] Wrote perturbation metacell h5ad: {h5ad_path}")
        return pb_adata, summary_df, h5ad_path

    return pb_adata, summary_df, None

# --------- Step 3: pseudobulk per (population × sample) (optional) -------- #
def compute_pseudobulk_per_population(adata, population_col, sample_col, covariate_col, min_cells, outdir):
    if population_col not in adata.obs.columns or sample_col not in adata.obs.columns:
        print("[ERROR] '{}' or '{}' not in adata.obs".format(population_col, sample_col), file=sys.stderr)
        sys.exit(1)

    use_counts = "counts" in adata.layers
    if use_counts:
        print("[INFO] Using adata.layers['counts'] for pseudobulk.")
    else:
        print("[WARN] No counts layer found; using adata.X (may be normalized/logged).")

    obs = adata.obs[[population_col, sample_col]].astype(str).copy()
    obs["group"] = obs[population_col] + "|" + obs[sample_col]
    vc = obs["group"].value_counts()
    valid_groups = vc[vc >= int(min_cells)].index.tolist()
    print("[INFO] Valid pseudobulk groups: {} (min_cells={})".format(len(valid_groups), min_cells))

    from .disk_differential import root_and_rows, read_rows
    disk_rows = root_and_rows(adata)

    rows = []
    linear_rows = []
    colnames = []

    for gid in valid_groups:
        pop, samp = gid.split("|", 1)
        idx = obs.index[obs["group"] == gid]
        if idx.size == 0:
            continue

        if disk_rows is not None:
            root, positions = disk_rows
            positions = np.arange(root.n_obs) if isinstance(positions, slice) else positions
            chosen = positions[np.asarray(adata.obs_names.isin(idx))]
            source = root.layers["counts"] if use_counts else root.X
            # Sum bounded row blocks, retaining only one feature vector per group.
            summed = np.zeros(adata.n_vars, dtype=np.float64)
            for start in range(0, len(chosen), 128):
                block = read_rows(source, chosen[start:start + 128])
                summed += np.asarray(block.sum(axis=0)).ravel()
            X = None
        else:
            sub = adata[adata.obs_names.isin(idx), :].copy()
            X = sub.layers["counts"] if use_counts else sub.X

        if disk_rows is not None:
            pass
        elif sps.issparse(X):
            summed = np.asarray(X.sum(axis=0)).ravel()
        else:
            X = _ensure_numeric_matrix(X)
            summed = np.sum(X, axis=0)

        total = float(np.sum(summed))
        if total <= 0.0:
            cptt = np.zeros_like(summed, dtype=float)
        else:
            cptt = (summed / total) * 1.0e4
        log_cptt = np.log2(cptt + 1.0)

        rows.append(log_cptt)
        linear_rows.append(cptt)
        colnames.append(gid)

    if len(rows) == 0:
        print("[ERROR] No pseudobulk groups passed threshold.", file=sys.stderr)
        sys.exit(1)

    log_matrix = np.vstack(rows).T  # genes × groups
    lin_matrix = np.vstack(linear_rows).T
    df = pd.DataFrame(log_matrix, index=adata.var_names.astype(str), columns=colnames)
    method = "counts_log2CP10k" if use_counts else "avgExpr_like"

    # --- Ensure proper gene identifiers for pseudobulk rows ---
    if "gene_symbols" in adata.var.columns:
        df.index = adata.var["gene_symbols"].astype(str)
    elif "features" in adata.var.columns:
        df.index = adata.var["features"].astype(str)
    elif not isinstance(df.index[0], str):
        df.index = df.index.astype(str)
    print("[INFO] Pseudobulk gene index set ({} rows)".format(len(df.index)))

    if not os.path.isdir(outdir):
        os.makedirs(outdir)

    tsv_path = os.path.join(outdir, "pseudobulk_{}_{}_by_{}.tsv".format(method, population_col, sample_col))
    df.to_csv(tsv_path, sep="\t")
    print("[INFO] Wrote pseudobulk TSV: {}".format(tsv_path))

    # --- Build AnnData with metadata merged from single-cell obs ---
    # Interim h5ad with pseudobulk matrix
    pb_adata = ad.AnnData(X=df.values.T)  # obs = groups, var = genes
    pb_adata.var.index = df.index.astype(str)
    pb_adata.layers["counts"] = np.asarray(lin_matrix.T, dtype=float)

    # --- Decompose and define metadata ---
    populations = [c.split("|", 1)[0] for c in df.columns]
    samples = [c.split("|", 1)[1] for c in df.columns]

    # The obs index (obs_names) becomes the population label directly
    pb_adata.obs.index = pd.Index(populations, name=population_col)

    # Retain metadata for clarity
    pb_adata.obs.index = pd.Index(df.columns, name="GroupID")
    pb_adata.obs[population_col] = populations
    pb_adata.obs["Sample"] = samples
    pb_adata.obs["Population"] = populations
    pb_adata.uns["pseudobulk_method"] = "pseudobulk"
    pb_adata.uns["log1p"] = {"base": 2.0}
    # Preserve lineage hierarchy if present in input AnnData
    lineage_order = _extract_lineage_order(adata, population_col)
    if lineage_order is not None:
        pb_adata.uns["lineage_order"] = lineage_order
        print(f"[INFO] Preserved lineage_order from input (n={len(lineage_order)}).")
    elif "lineage_order" not in getattr(adata, "uns", {}):
        print("[WARN] lineage_order not found in input AnnData; skipping preservation.")


    # --- Attach covariate metadata from original adata.obs ---
    if covariate_col in adata.obs.columns and sample_col in adata.obs.columns:
        sample_cov = (
            adata.obs[[sample_col, covariate_col]]
            .drop_duplicates()
            .set_index(sample_col)[covariate_col]
        )
        pb_adata.obs[covariate_col] = pb_adata.obs["Sample"].map(sample_cov)
        n_missing = pb_adata.obs[covariate_col].isna().sum()
        if n_missing:
            print(f"[WARN] {n_missing} pseudobulk groups missing '{covariate_col}' after mapping.")
        else:
            print(f"[INFO] Attached covariate column '{covariate_col}' to pseudobulk metadata.")
    else:
        print(f"[WARN] Could not attach covariate '{covariate_col}' — column missing in adata.obs.")

    # --- FILTER: Remove invalid pseudobulks before DE ---
    print("[INFO] Filtering low-quality pseudobulks...")

    # 1) Drop pseudobulks with fewer than the required number of cells
    if "n_cells" in pb_adata.obs.columns:
        before = pb_adata.n_obs
        pb_adata = pb_adata[pb_adata.obs["n_cells"] >= min_cells].copy()
        after = pb_adata.n_obs
        #print(f"[DEBUG] Removed {before - after} pseudobulks with <{min_cells} cells")

    # 2) Drop cell types lacking ≥2 pseudobulks per condition
    valid_groups = []
    for pop in pb_adata.obs[population_col].unique():
        sub = pb_adata.obs[pb_adata.obs[population_col] == pop]
        counts = sub[covariate_col].value_counts()
        if all(counts.get(c, 0) >= 2 for c in counts.index):
            valid_groups.append(pop)
        else:
            #print(f"[WARN] Removing '{pop}' (insufficient pseudobulks per condition: {dict(counts)})")
            pass

    before = pb_adata.n_obs
    pb_adata = pb_adata[pb_adata.obs[population_col].isin(valid_groups)].copy()
    after = pb_adata.n_obs
    print(f"[DEBUG] Removed {before - after} pseudobulks lacking >=2 replicates per condition | {after} retained / {before} total")

    h5ad_path = os.path.join(outdir, "pseudobulk_{}_{}.h5ad".format(method, population_col))
    pb_adata.write(h5ad_path)
    print("[INFO] Wrote pseudobulk h5ad: {}".format(h5ad_path))

    # --- Optional QC check ---
    pseudobulk_value_check = False
    if pseudobulk_value_check:
        gene = "SLC39A8"
        if gene in df.index:
            print("\n[QC] Pseudobulk log2CP10k expression for", gene)
            info = df.loc[gene]
            records = []
            for gid, val in info.items():
                if gid.startswith("AT1|"):
                    pop, samp = gid.split("|", 1)
                    records.append((samp, val))
            if records:
                if "Sample" in pb_adata.obs.columns and covariate_col in pb_adata.obs.columns:
                    cond_map = dict(pb_adata.obs[["Sample", covariate_col]].drop_duplicates().values)
                else:
                    cond_map = {}
                print("{:<25s} {:<10s} {:>10s}".format("Sample", covariate_col, "log2CP10k"))
                for samp, val in sorted(records):
                    cond = cond_map.get(samp, "NA")
                    print("{:<25s} {:<10s} {:>10.3f}".format(samp, cond, val))
            else:
                print("[QC] No AT1 entries found for", gene)
        else:
            print("[QC] Gene", gene, "not found in pseudobulk matrix.")
        sys.exit("[INFO] QC check complete. Exiting early after pseudobulk verification.")

    return tsv_path, h5ad_path


# --------- Step 4: per-population DE and pooled/global/co-reg logic -------- #

INDEPENDENT_FILTER_EXPR_THRESHOLD = 0.1
INDEPENDENT_FILTER_MIN_SAMPLES = 2


def _independent_filter_mask(matrix):
    """Genes worth carrying into the multiple-testing correction.

    A gene detected in fewer than INDEPENDENT_FILTER_MIN_SAMPLES rows above
    INDEPENDENT_FILTER_EXPR_THRESHOLD cannot support a real call, but it still adds one to the
    Benjamini-Hochberg denominator and so penalises every other gene. Restricting the
    correction to the detected genes is standard independent filtering.

    The moderated t-test has always done this. The Scanpy branch did not, which made the two
    branches disagree for a reason that was not statistical. On Adams 2020 alveolar-fibroblast
    metacells the expression filter keeps 17,803 of 36,601 genes, and moving Scanpy's
    correction onto that subset took its FDR-significant count from 47 to 164. Both branches
    now call this function, so neither can drift from the other.

    matrix rows are samples, metacells or cells, columns are genes.
    """
    dense = matrix.toarray() if sps.issparse(matrix) else np.asarray(matrix)
    detected = np.sum(dense > INDEPENDENT_FILTER_EXPR_THRESHOLD, axis=0)
    return np.asarray(detected).ravel() >= INDEPENDENT_FILTER_MIN_SAMPLES


def _rank_genes_scanpy(two_group_adata, groupby, case_label, control_label, method, *, _adjust_fdr=True):
    from .lipid_scale import full_imputed_bh_mask
    from .imputed_scale import uses_imputed_scale
    from .disk_differential import root_and_rows, rank_features
    if root_and_rows(two_group_adata) is not None:
        return rank_features(two_group_adata, groupby, case_label, control_label, method,
                             _rank_genes_scanpy, _bh_fdr, _independent_filter_mask)
    # Run Scanpy DE and return names, pvals_adj, log2fc, raw pvals as Series for the case vs control
    two_for_rank = _prepare_scanpy_rank_input(two_group_adata)

    if 'log1p' in two_for_rank.uns and 'base' not in two_for_rank.uns['log1p']:
        two_for_rank.uns['log1p']['base'] = None

    sc.tl.rank_genes_groups(two_for_rank,
                            groupby=groupby,
                            groups=[case_label],
                            reference=control_label,
                            method=method,
                            use_raw=False)
    rg = two_for_rank.uns["rank_genes_groups"]
    two_group_adata.uns["rank_genes_groups"] = rg
    names = pd.Index(rg["names"][case_label]).astype(str)
    pvals_raw = pd.Series(rg["pvals"][case_label], index=names, name="pval").astype(float)

    # Independent filtering, matching the moderated t-test branch.
    # Scanpy corrects across every gene in the matrix. On Adams 2020 alveolar-fibroblast
    # metacells that is 36,601 genes, of which only 17,803 are detected, so 18,798 undetected
    # genes were inflating the denominator and nothing else. Recomputing Benjamini-Hochberg on
    # the detected genes took the FDR-significant count from 47 to 164 and removed a
    # difference between the two branches that was never statistical.
    # A gene outside the filter takes an FDR of 1.0, exactly as _moderated_t_test now does.
    # It was tested and has a raw p; failing independent filtering means it cannot be called
    # significant, which is an adjusted p of 1, not an absent one. Both branches must agree,
    # or the same gene would be non-significant under one unit and missing under the other.
    lipid_mask = full_imputed_bh_mask(two_group_adata) if _adjust_fdr else None
    mask = (np.ones(two_group_adata.n_vars, dtype=bool) if uses_imputed_scale(two_group_adata)
            else _independent_filter_mask(two_group_adata.X))
    keep = pd.Series(mask, index=pd.Index(two_group_adata.var_names).astype(str))
    keep = keep.reindex(names).fillna(False).to_numpy()
    finite = np.isfinite(pvals_raw.to_numpy())
    if lipid_mask is not None and not finite.all():
        raise ValueError("An imputed raw p value is nonfinite; stop rather than shrink the BH family.")
    selected = keep & finite
    adjusted = np.ones(len(names), dtype=float)
    if _adjust_fdr and selected.any():
        adjusted[selected] = _bh_fdr(pvals_raw.to_numpy()[selected])
    pvals_adj = pd.Series(adjusted, index=names, name="fdr")
    if diagnostic_report:
        print(f"[INFO] Scanpy FDR corrected over {int(selected.sum())} eligible features "
              f"of {len(names)}")
    logfc_ln = pd.Series(rg["logfoldchanges"][case_label], index=names, name="logfc_ln").astype(float)
    logfc = pd.Series(_ln_to_log2(logfc_ln.values), index=names, name="log2fc")
    if uses_imputed_scale(two_group_adata):
        exact = _compute_pseudobulk_log2fc(two_group_adata, groupby, case_label, control_label)
        logfc = exact["log2fc"].reindex(names)
        # Any consumer of stored Scanpy results must see the same corrected
        # folds as the exported differential table. Preserve its approximation
        # separately for audit; scores and raw p values are untouched.
        rg["scanpy_logfoldchanges_approximate"] = rg["logfoldchanges"].copy()
        rg["logfoldchanges"] = np.rec.fromarrays([logfc.to_numpy(dtype=float)], names=[case_label])
        rg["params"]["logfoldchange_definition"] = "log2_ratio_of_arithmetic_mean_linear_predictions_no_added_pseudocount"
    return names, pvals_adj, logfc, pvals_raw


def _prepare_scanpy_rank_input(two_group_adata):
    """Ensure matrix is log-transformed before calling Scanpy rank_genes_groups."""
    from .imputed_scale import uses_imputed_scale, prediction_encoding, statistical_view
    if uses_imputed_scale(two_group_adata):
        prediction_encoding(two_group_adata)
        return statistical_view(two_group_adata)
    if "log1p" in two_group_adata.uns:
        return two_group_adata

    X = two_group_adata.X
    max_val = None
    if sps.issparse(X):
        try:
            max_val = X.max()
            if hasattr(max_val, "A"):
                max_val = max_val.A.max()
            else:
                max_val = float(max_val)
        except Exception:
            max_val = None
    else:
        try:
            max_val = float(np.max(X))
        except Exception:
            max_val = None

    # Heuristic: raw counts typically exceed 20, whereas log-normalised values are ~<15
    if max_val is not None and max_val > 20:
        ad = two_group_adata.copy()
        ad.raw = None
        if not sps.issparse(ad.X):
            ad.X = np.asarray(ad.X, dtype=float)
        sc.pp.normalize_total(ad, target_sum=1e4, inplace=True)
        sc.pp.log1p(ad)
        return ad
    return two_group_adata


def _extract_expression_matrix(pop_data):
    """Return matrix, gene names, and logging metadata for fold-change computation."""
    from .disk_differential import expression_reader
    disk_input = expression_reader(pop_data)
    if disk_input is not None:
        return disk_input
    if getattr(pop_data, "raw", None) is not None:
        matrix = pop_data.raw.X
        genes = np.asarray(pop_data.raw.var_names.astype(str))
        return matrix, genes, False, None

    if "counts" in getattr(pop_data, "layers", {}):
        matrix = pop_data.layers["counts"]
        genes = np.asarray(pop_data.var_names.astype(str))
        return matrix, genes, False, None

    matrix = pop_data.X
    genes = np.asarray(pop_data.var_names.astype(str))

    log1p_info = pop_data.uns.get("log1p", {})
    logged = bool(log1p_info)
    log_base = log1p_info.get("base", None)

    if not logged:
        max_val = None
        if sps.issparse(matrix):
            if matrix.nnz > 0:
                max_val = float(matrix.max())
        else:
            if matrix.size > 0:
                max_val = float(np.nanmax(matrix))
        if max_val is not None and max_val <= 20:
            logged = True

    return matrix, genes, logged, log_base


def _matrix_to_numpy(matrix):
    if sps.issparse(matrix):
        return matrix.toarray()
    return np.asarray(matrix, dtype=float)


def _imputed_abundance_folds(pop_data, case_mask, ctrl_mask):
    """Exact abundance ratios from declared X, independent of raw/counts layers."""
    from scipy.special import logsumexp
    from .imputed_scale import prediction_encoding, inverse_predictions, fold_convention
    from .disk_differential import root_and_rows, FeatureReader
    encoding = prediction_encoding(pop_data)
    scale, base, offset = encoding
    found = root_and_rows(pop_data)
    source = FeatureReader(found[0].X, found[1]) if found else pop_data.X
    if sps.issparse(source):
        source = source.tocsc()
    case_log, control_log = [], []
    width = max(1, min(256, 8_000_000 // max(1, pop_data.n_obs)))
    for start in range(0, pop_data.n_vars, width):
        block = _matrix_to_numpy(source[:, start:start + width])
        if not np.isfinite(block).all():
            raise ValueError("Nonfinite imputed values; stop rather than fill values or reduce the panel.")
        if base is not None and offset == 0:
            # A plain log has no +1. Log-sum-exp preserves very low native
            # baselines without underflowing the ratio or adding an offset.
            lc = (logsumexp(block[case_mask] * np.log(base), axis=0)
                  - np.log(case_mask.sum())) / np.log(2)
            ln = (logsumexp(block[ctrl_mask] * np.log(base), axis=0)
                  - np.log(ctrl_mask.sum())) / np.log(2)
        else:
            linear = inverse_predictions(block, encoding)
            if np.any(linear < 0):
                raise ValueError("Signed activity scores do not define abundance fold changes. "
                                 "Discuss the effect statistic; do not shift or clip the scores.")
            with np.errstate(divide="ignore"):
                lc = np.log2(linear[case_mask].mean(axis=0))
                ln = np.log2(linear[ctrl_mask].mean(axis=0))
        case_log.append(lc)
        control_log.append(ln)
    lc, ln = np.concatenate(case_log), np.concatenate(control_log)
    with np.errstate(invalid="ignore", over="ignore", under="ignore"):
        folds = lc - ln
        case_mean, control_mean = np.exp2(lc), np.exp2(ln)
    status = np.full(pop_data.n_vars, "finite", dtype=object)
    status[np.isneginf(ln) & np.isfinite(lc)] = "control_mean_zero"
    status[np.isneginf(lc) & np.isfinite(ln)] = "case_mean_zero"
    status[np.isneginf(lc) & np.isneginf(ln)] = "both_means_zero"
    result = pd.DataFrame({"log2fc": folds, "case_mean_log2": lc, "control_mean_log2": ln,
                           "case_mean_linear": case_mean, "control_mean_linear": control_mean,
                           "fold_status": status}, index=pop_data.var_names.astype(str))
    from .imputed_scale import uses_native_lipid_test_scale
    if (uses_native_lipid_test_scale(pop_data) or pop_data.uns.get('lipid_output_version') == 'CPTT-202-v1') and scale == 'log2p1':
        # Expression means follow the delivered positive encoding. The effect
        # remains log2(mean A_case / mean A_control), not their difference.
        result['case_mean_expr'] = np.logaddexp2(0., lc)
        result['control_mean_expr'] = np.logaddexp2(0., ln)
    result.attrs["fold_convention"] = fold_convention(pop_data)
    return result


def _compute_pseudobulk_log2fc(pop_data, covariate_col, case_label, control_label):
    cond = pop_data.obs[covariate_col].astype(str).values
    case_mask = cond == str(case_label)
    ctrl_mask = cond == str(control_label)
    if case_mask.sum() == 0 or ctrl_mask.sum() == 0:
        return pd.DataFrame(columns=["log2fc", "case_mean", "control_mean"])

    from .imputed_scale import uses_imputed_scale
    if uses_imputed_scale(pop_data):
        return _imputed_abundance_folds(pop_data, case_mask, ctrl_mask)

    matrix, genes, logged, log_base = _extract_expression_matrix(pop_data)
    # Fold changes depend on each feature's means, not a dense matrix containing
    # every feature. CSC makes these bounded feature reads fast for sparse RNA.
    if sps.issparse(matrix):
        matrix = matrix.tocsc()
    width = max(1, min(256, 8_000_000 // max(1, matrix.shape[0])))
    case_means, control_means = [], []
    for start in range(0, len(genes), width):
        block = _matrix_to_numpy(matrix[:, start:start + width])
        if logged:
            linear = np.expm1(block) if log_base is None or np.isclose(log_base, np.e) else np.power(log_base, block) - 1.0
        else:
            linear = block
        case_means.append(linear[case_mask].mean(axis=0))
        control_means.append(linear[ctrl_mask].mean(axis=0))
    mean_case = np.concatenate(case_means) if case_means else np.array([])
    mean_ctrl = np.concatenate(control_means) if control_means else np.array([])
    eps = 1.0
    log2fc = np.log2((mean_case + eps) / (mean_ctrl + eps))
    case_mean_log2 = np.log2(mean_case + eps)
    control_mean_log2 = np.log2(mean_ctrl + eps)
    df = pd.DataFrame(
        {
            "log2fc": log2fc.astype(float),
            "case_mean_log2": case_mean_log2.astype(float),
            "control_mean_log2": control_mean_log2.astype(float),
            "case_mean_linear": mean_case.astype(float),
            "control_mean_linear": mean_ctrl.astype(float),
        },
        index=genes.astype(str),
    )
    if "gene_symbols" in pop_data.var.columns:
        symbol_map = pop_data.var["gene_symbols"].astype(str).to_dict()
        df.index = [symbol_map.get(g, g) for g in df.index]
        df = df.groupby(level=0).mean()
    df.index.name = "gene"
    return df


def _moderated_t_test(adata, covariate_col, case_label, control_label, pop, *, store_full_log=True):
    """
    Limma-like moderated t-test with empirical Bayes shrinkage.
    Now performs independent filtering: expression filtering only
    affects FDR correction, not test-statistic computation.
    """
    from scipy import stats
    import numpy as np, pandas as pd
    from statsmodels.stats.multitest import multipletests
    from .lipid_scale import full_imputed_bh_mask
    from .imputed_scale import uses_imputed_scale, prediction_encoding, statistical_values

    if uses_imputed_scale(adata):
        prediction_encoding(adata)

    lipid_mask = full_imputed_bh_mask(adata)

    cond = adata.obs[covariate_col].astype(str)
    case_mask = cond == str(case_label)
    ctrl_mask = cond == str(control_label)

    from .disk_differential import root_and_rows, FeatureReader
    found = root_and_rows(adata)
    matrix = FeatureReader(found[0].X, found[1]) if found is not None else adata.X
    if sps.issparse(matrix):
        matrix = matrix.tocsc()
    genes = np.asarray(adata.var_names)

    n_case, n_ctrl = int(case_mask.sum()), int(ctrl_mask.sum())
    if n_case < 2 or n_ctrl < 2:
        if diagnostic_report:
            print(f"[DEBUG] Skipping {pop} (insufficient pseudobulks per condition after case/control filtering)")
        return pd.DataFrame(columns=["gene","log2fc","t","pval","fdr"]), 0

    # --- Compute t/p for all genes first (no filtering yet) ---
    if found is not None:
        from .disk_differential import moderated_inputs
        mean_case, mean_ctrl, var_case, var_ctrl, filter_mask = moderated_inputs(
            adata, case_mask, ctrl_mask, INDEPENDENT_FILTER_EXPR_THRESHOLD, INDEPENDENT_FILTER_MIN_SAMPLES)
    else:
        means_case, means_ctrl, vars_case, vars_ctrl, masks = [], [], [], [], []
        width = max(1, min(256, 8_000_000 // max(1, matrix.shape[0])))
        for start in range(0, len(genes), width):
            block = matrix[:, start:start + width]
            block = block.toarray() if sps.issparse(block) else np.asarray(block)
            block = statistical_values(block, adata)
            X_case, X_ctrl = block[np.asarray(case_mask)], block[np.asarray(ctrl_mask)]
            means_case.append(X_case.mean(0))
            means_ctrl.append(X_ctrl.mean(0))
            vars_case.append(X_case.var(0, ddof=1))
            vars_ctrl.append(X_ctrl.var(0, ddof=1))
            masks.append(_independent_filter_mask(np.vstack([X_case, X_ctrl])))
        mean_case, mean_ctrl = np.concatenate(means_case), np.concatenate(means_ctrl)
        var_case, var_ctrl = np.concatenate(vars_case), np.concatenate(vars_ctrl)
    s2 = (var_case + var_ctrl) / 2

    # Empirical Bayes shrinkage
    s2_prior = np.median(s2)
    shrink_factor = 0.2
    s2_shrunk = (1 - shrink_factor) * s2 + shrink_factor * s2_prior
    se = np.sqrt(s2_shrunk / n_case + s2_shrunk / n_ctrl)
    se = np.maximum(se, 1e-12)

    diff = mean_case - mean_ctrl
    reported_fold = (_compute_pseudobulk_log2fc(adata, covariate_col, case_label, control_label)["log2fc"].to_numpy()
                     if uses_imputed_scale(adata) else diff)

    # --- NEW: persist full (unfiltered) log2FC for this population ---
    # Note: this is a side-effect; we collect these across populations later.
    if store_full_log:
        if found is not None or adata.is_view:
            target_uns = getattr(adata, '_analysis_transient_uns', {})
            adata._analysis_transient_uns = target_uns
        else:
            target_uns = adata.uns
        if "full_log2fc" not in target_uns:
            target_uns["full_log2fc"] = {}
        target_uns["full_log2fc"][str(pop)] = pd.Series(
            np.asarray(reported_fold).ravel(), index=np.asarray(adata.var_names), dtype=float
        )

    tvals = diff / se

    pvals = 2 * stats.t.sf(np.abs(tvals), df=n_case + n_ctrl - 2)

    # --- Independent filtering for FDR correction ---
    if found is None:
        filter_mask = np.concatenate(masks)
    if lipid_mask is not None:
        filter_mask = lipid_mask
        if not np.isfinite(pvals).all():
            raise ValueError("An imputed raw p value is nonfinite; stop rather than shrink the BH family.")

    # Apply BH-FDR to filtered subset only
    filt_mask = filter_mask & np.isfinite(pvals)
    pvals_filt = pvals[filt_mask]
    genes_filt = genes[filt_mask]

    if len(pvals_filt) == 0:
        print(f"[WARN] {pop}: No genes passed expression filter.")
        return pd.DataFrame(columns=["gene","log2fc","t","pval","fdr"]), 0

    _, fdr_filt, _, _ = multipletests(pvals_filt, method="fdr_bh")

    # Map FDRs back to the full array. A gene the independent filter excluded still HAS a
    # test -- it carries a log2 fold and a raw p -- so it needs an adjusted p as well. Not
    # surviving the filter means it cannot be called significant, and the adjusted p that
    # expresses that is 1.0, not "no value". Writing NaN here produced 2,703,362 empty FDR
    # fields across the v8 index, and an empty field is not a statistic: a query for
    # "fdr > 0.5" silently dropped those genes instead of returning them as non-significant.
    fdr = np.ones_like(pvals, dtype=float)
    fdr[filt_mask] = fdr_filt

    # --- Diagnostics ---
    tested_genes = int(np.sum(filt_mask))
    if found is not None or adata.is_view:
        target_uns = getattr(adata, '_analysis_transient_uns', {})
        adata._analysis_transient_uns = target_uns
    else:
        target_uns = adata.uns
    target_uns[f"tested_genes_{pop}"] = tested_genes

    if diagnostic_report:
        print(f"[DEBUG] {pop} moderated t-test (EB):")
        print(f"  [INFO]  total genes = {len(genes)}")
        print(f"  [INFO]  tested (after filter) = {tested_genes}")
        print(f"  [INFO]  min raw p = {np.nanmin(pvals):.3e}, median = {np.nanmedian(pvals):.3e}")
        if np.isfinite(fdr).any():
            print(f"  [INFO]  min adj p = {np.nanmin(fdr):.3e}, median = {np.nanmedian(fdr):.3e}")
        if "PROSER2" in genes:
            gi = np.where(genes == "PROSER2")[0][0]
            print(f"[DEBUG] PROSER2 (moderated t): p={pvals[gi]:.3e}, FDR={fdr[gi]:.3e}")

    # --- Output for all genes ---
    df_out = pd.DataFrame({
        "gene": genes.astype(str),
        "log2fc": reported_fold.astype(float),
        "t": tvals.astype(float),
        "pval": pvals.astype(float),
        "fdr": fdr.astype(float)
    })

    # Drop only rows with non-finite pvals for safety
    df_out = df_out.loc[np.isfinite(df_out["pval"])].copy()

    return df_out, tested_genes

def _top_coreg_patterns(per_pop_de, pop_order, alpha, use_rawp, stage_callback=None):
    """Top 4 multi-population sign patterns of per-population DE hits (moved verbatim from
    run_de_for_comparisons so the splicing heatmap reuses it). Sets sig_metric on each per_pop_de frame."""
    # Assemble per-gene vector over populations (for co-reg patterning)
    # vector entries: 1 if (p<0.10 & log2fc>0), -1 if (p<0.10 & log2fc<0), else 0
    pattern_mat = {}
    if stage_callback is not None:
        stage_callback(phase="patterns", label="", completed=0, total=1)
    for pop in pop_order:
        dfp = per_pop_de.get(str(pop), None)
        if dfp is None:
            continue
        # For *all* genes tested, we need p-values; reconstruct: if absent, set to 1, log2fc=0
        # Here we have only DEGs stored per_pop_de; build light dict from Scanpy per population
        # For robustness, mark only genes we kept; others as 0
        for g in dfp.index:
            if g not in pattern_mat:
                pattern_mat[g] = [0] * len(pop_order)
    # If no DEGs at all, pattern_mat remains empty
    # We will rebuild pattern_mat from Scanpy outputs if needed
    # Extract p<0.10 using available per_pop_de frames (their fdr is BH<alpha; we need raw p<0.10).
    # As raw p are not available from stored df, approximate: use fdr as a proxy upper bound.
    # To improve sensitivity for pattern coding, fall back to fdr<0.10 here.
    for j, pop in enumerate(pop_order):
        dfp = per_pop_de.get(str(pop), None)
        if dfp is None or dfp.empty:
            continue

        # --- define the significance metric consistent with --use_rawp ---
        if use_rawp and "pval" in dfp.columns:
            dfp["sig_metric"] = dfp["pval"]
        else:
            dfp["sig_metric"] = dfp["fdr"]

        sel = dfp.index[(dfp["sig_metric"].values < alpha)]

        sgn = np.sign(dfp.loc[sel, "log2fc"].values)
        for k, g in enumerate(sel):
            if g not in pattern_mat:
                pattern_mat[g] = [0] * len(pop_order)
            pattern_mat[g][j] = int(1 if sgn[k] > 0 else (-1 if sgn[k] < 0 else 0))

    # Patterns
    pattern_series = pd.Series({g: tuple(v) for g, v in pattern_mat.items()})
    # Compute counts excluding pure global (all 1 or all -1) and local (only one non-zero)
    def _is_global(t):
        if len(t) == 0:
            return False
        all_pos = all([x == 1 for x in t if True])
        all_neg = all([x == -1 for x in t if True])
        return all_pos or all_neg

    def _is_local(t):
        return sum([1 for x in t if x != 0]) == 1

    subset_for_freq = pattern_series[~pattern_series.apply(_is_global) & ~pattern_series.apply(_is_local)]
    pattern_freq = subset_for_freq.value_counts().sort_values(ascending=False)
    top_patterns = [list(pat) for pat in pattern_freq.index[:4]]
    return top_patterns


def _assign_de_groups(detailed, per_pop_de, pop_order, pooled_overall, coreg_df, alpha, fc_thresh, use_rawp,
                      stage_callback=None):
    """Assign each gene significant in >= 1 population to global, local or co-regulated (moved verbatim from
    run_de_for_comparisons so the splicing heatmap reuses it)."""
    # Final gene assignment to group (global/local/co-regulated)
    # Start from genes significant in at least one population (original DE step)
    if detailed.empty:
        assigned = pd.DataFrame(columns=["gene", "group", "key_p", "key_log2fc", "population_or_pattern"])
    else:
        deg_genes = sorted(detailed["gene"].unique().tolist())
        # Compute global criterion: pO<0.05 and pi<0.05 for at least 2 populations with consistent sign
        # Use pooled_overall.fdr as pO; for pi, we approximate using fdr per population
        global_hits = []
        local_hits = []
        coreg_hits = []

        # Build per-pop lookup
        perpop_lookup = {}
        for pop in pop_order:
            dfp = per_pop_de.get(str(pop), None)
            if dfp is None or dfp.empty:
                continue
            perpop_lookup[pop] = dfp

        # Reuse exact row positions rather than rescan every pooled feature
        # for every DEG. Preserve original row order and duplicate index labels.
        coreg_rows = coreg_df.groupby("gene", sort=False).indices if not coreg_df.empty else {}
        for gene_number, g in enumerate(deg_genes):
            if stage_callback is not None and gene_number % 1000 == 0:
                stage_callback(phase="assignment", label="", completed=gene_number, total=len(deg_genes))
            # collect per-pop signs where significance metric < alpha
            s = []
            for pop in pop_order:
                dfp = perpop_lookup.get(pop, None)
                if dfp is None or (g not in dfp.index):
                    continue

                sig_val = (
                    float(dfp.loc[g, "pval"])
                    if use_rawp and "pval" in dfp.columns
                    else float(dfp.loc[g, "fdr"])
                )

                if sig_val < alpha:
                    s.append(np.sign(float(dfp.loc[g, "log2fc"])))

            consistent = (len(s) >= 2) and (all([x > 0 for x in s]) or all([x < 0 for x in s]))

            is_global = False
            key_log2fc = np.nan
            key_p = np.nan
            key_label = ""

            if (not pooled_overall.empty) and (g in pooled_overall.index):
                sig_val = (
                    float(pooled_overall.loc[g, "pval"])
                    if use_rawp and "pval" in pooled_overall.columns
                    else float(pooled_overall.loc[g, "fdr"])
                )
                if sig_val < alpha and consistent:
                    is_global = True
                    key_p = float(pooled_overall.loc[g, "fdr"])
                    key_log2fc = float(pooled_overall.loc[g, "log2fc"])
                    key_label = "overall"

            if is_global:
                global_hits.append([g, "global", key_p, key_log2fc, key_label])
                continue

            # local: only one population with DE (fdr<0.05 & |log2fc|>log2(fc_thresh))
            de_pops = []
            min_p = 1.0
            best_fc = 0.0
            best_pop = ""
            for pop in pop_order:
                dfp = perpop_lookup.get(pop, None)
                if dfp is None or (g not in dfp.index):
                    continue
                sig_val = (
                    float(dfp.loc[g, "pval"])
                    if use_rawp and "pval" in dfp.columns
                    else float(dfp.loc[g, "fdr"])
                )
                if sig_val < alpha and np.abs(float(dfp.loc[g, "log2fc"])) > np.log2(fc_thresh):
                    de_pops.append(pop)
                    pval = float(dfp.loc[g, "fdr"])
                    if pval < min_p:
                        min_p = pval
                        best_fc = float(dfp.loc[g, "log2fc"])
                        best_pop = pop

            if len(de_pops) == 1:
                local_hits.append([g, "local", min_p, best_fc, best_pop])
                continue

            # co-reg: among top patterns, if pooled comparison has smallest p
            if g in coreg_rows:
                rows = coreg_df.iloc[coreg_rows[g]]
                if not rows.empty:
                    valid_rows = rows.loc[np.isfinite(rows["fdr"].astype(float))]
                    if valid_rows.empty:
                        continue  # skip if all FDRs are NaN

                    idx_min = valid_rows["fdr"].astype(float).idxmin()
                    r = valid_rows.loc[idx_min]

                    # r might be a Series (single row) or a DataFrame row
                    if isinstance(r, pd.Series):
                        fdr_val = float(r["fdr"])
                        log2fc_val = float(r["log2fc"])
                        pattern_str = str(r["pattern"])
                    else:
                        fdr_val = float(r["fdr"].iloc[0])
                        log2fc_val = float(r["log2fc"].iloc[0])
                        pattern_str = str(r["pattern"].iloc[0])

                    coreg_hits.append([g, "co-regulated", fdr_val, log2fc_val, pattern_str])

                    continue

            # If ambiguous, assign to local with smallest per-pop p (if any) else skip
            if len(de_pops) >= 2:
                # choose the pop with smallest fdr
                min_p = 1.0
                best_fc = 0.0
                best_pop = ""
                for pop in de_pops:
                    pval = (
                        float(perpop_lookup[pop].loc[g, "pval"])
                        if use_rawp and "pval" in perpop_lookup[pop].columns
                        else float(perpop_lookup[pop].loc[g, "fdr"])
                    )
                    if pval < min_p:
                        min_p = pval
                        best_fc = float(perpop_lookup[pop].loc[g, "log2fc"])
                        best_pop = pop
                local_hits.append([g, "local", min_p, best_fc, best_pop])

        assigned = pd.DataFrame(global_hits + local_hits + coreg_hits,
                                columns=["gene", "group", "key_p", "key_log2fc", "population_or_pattern"])
    return assigned


def run_de_for_comparisons(adata,
                           population_col,
                           covariate_col,
                           case_label,
                           control_label,
                           method,
                           alpha,
                           fc_thresh,
                           min_cells_per_group,
                           use_rawp=False,
                           progress_callback=None,
                           min_replicates_per_group=2,
                           cell_state_override=None,
                           stage_callback=None):

    # Filter to cells with both labels present
    keep = adata.obs[covariate_col].isin([case_label, control_label])
    sub = adata if bool(np.asarray(keep).all()) else adata[keep]
    total_cells = sub.n_obs

    # Under pseudobulk the rows of sub.obs are SAMPLES, not cells, so the size
    # check below counts replicates. Gating those with a cells-per-group number
    # deletes whole populations: at min_cells_per_group=3 this dropped 18 of 57
    # population x contrast tests to 0 tested genes on the COPD metacell atlas,
    # because the control arm never exceeded 4 replicates. The moderated t-test
    # itself requires only 2 per arm (see _moderated_t_test), so pseudobulk gates
    # on min_replicates_per_group and single-cell keeps the cell-count rule.
    is_pseudobulk = "pseudobulk" in str(adata.uns.get("pseudobulk_method", ""))
    if is_pseudobulk:
        min_cells = int(min_replicates_per_group)
    else:
        min_cells = int(min_cells_per_group)
        if total_cells < 200:
            min_cells = max(4, min_cells)

    populations = _ordered_categories_from_obs(sub.obs, population_col)

    # --- cell_state_override -------------------------------------------------
    # A cell state that exists only in disease has an empty control arm, so the
    # loop below skips it and the state yields no differential, no network and
    # no pathway result. On the CellRef2 metacell census aberrant basal has an
    # empty control arm in 25 of 97 contrasts and a control arm of 1 or 2 in 25
    # more. An override pairs such a state against a named normal state and runs
    # the SAME moderated t-test.
    #
    # A unit is a label and a row mask. A normal unit masks one state and takes
    # its two arms. An override unit masks the disease state in the case arm
    # together with the reference state in the control arm. Everything after the
    # mask is unchanged, so the override cannot drift from the standard method.
    de_units = [(str(p), sub.obs[population_col].astype(str) == str(p))
                for p in populations]
    override_labels = []
    if cell_state_override:
        _state = sub.obs[population_col].astype(str)
        _arm = sub.obs[covariate_col].astype(str)
        _present = set(_state)
        for _pair in cell_state_override:
            _d = str(_pair.get("disease_state", "")).strip()
            _r = str(_pair.get("reference_state", "")).strip()
            if not _d or not _r:
                print("[WARN] cell_state_override: a row lacks disease_state or "
                      "reference_state; skipped")
                continue
            _label = "{}__vs__{}".format(_d, _r)
            _missing = [s for s in (_d, _r) if s not in _present]
            if _missing:
                print("[WARN] cell_state_override: {} skipped, absent from this "
                      "comparison: {}".format(_label, ", ".join(_missing)))
                continue
            _case_mask = (_state == _d) & (_arm == str(case_label))
            _ctrl_mask = (_state == _r) & (_arm == str(control_label))
            n_c, n_k = int(_case_mask.sum()), int(_ctrl_mask.sum())
            print("[INFO] cell_state_override: {} | case {} | control {}".format(
                _label, n_c, n_k))
            de_units.append((_label, _case_mask | _ctrl_mask))
            override_labels.append(_label)
        print("[INFO] cell_state_override: {} of {} pairings usable here".format(
            len(override_labels), len(cell_state_override)))

    results_rows = []
    long_stats = []
    per_pop_de = {}
    all_genes = set(sub.var_names.astype(str))
    corrected_fc = None

    from .disk_differential import root_and_rows, bounded_materialize
    disk_dense = root_and_rows(sub) is not None
    if not disk_dense and not sps.issparse(sub.X):
        sub.X = _ensure_numeric_matrix(sub.X)

    disk_root = root_and_rows(sub)[0] if disk_dense else None

    # Per-population DE
    all_fold_values = {}
    for pop_number, (pop, pop_mask) in enumerate(de_units):
        if stage_callback is not None:
            stage_callback(phase="population", label=str(pop), completed=pop_number, total=len(de_units))
        pop_data = sub[pop_mask] if disk_dense else sub[pop_mask].copy()

        # size checks
        grp_sizes = pop_data.obs[covariate_col].value_counts()
        n_case = int(grp_sizes.get(case_label, 0))
        n_ctrl = int(grp_sizes.get(control_label, 0))
        if n_case < min_cells or n_ctrl < min_cells:
            results_rows.append([pop, n_case, n_ctrl, 0, 0])
            if progress_callback is not None:
                progress_callback()
            continue


        # --- Perform DE for individual population ---
        two = bounded_materialize(pop_data, max_bytes=(2 * 1024**3 if hasattr(disk_root.X, '_analysis_row_store') else 1024**3)) if disk_dense else pop_data

        # --- Choose test method based on pseudobulk flag ---
        if "pseudobulk" in adata.uns.get("pseudobulk_method", ""):
            # Use limma-like moderated t-test for pseudobulk
            df, tested_genes = _moderated_t_test(two, covariate_col, case_label, control_label, pop)
            df["gene"] = df["gene"].astype(str)
            names = df["gene"].astype(str)
            fdr = df["fdr"].astype(float)
            log2fc = df["log2fc"].astype(float)
            pvals_series = df["pval"].astype(float)

            # --- capture full log2FC vector for this population ---
            if "full_log2fc" in two.uns and str(pop) in two.uns["full_log2fc"]:
                all_fold_values[str(pop)] = two.uns["full_log2fc"][str(pop)]


        else:
            # Default Scanpy DE method
            try:
                names, fdr, log2fc, pvals_series = _rank_genes_scanpy(two, covariate_col, case_label, control_label, method)
                tested_genes = len(names)
            except ValueError as e:
                err = str(e)
                if (
                    "only contain one sample" in err
                    or "needs to be one of groupby" in err
                    or "does not exist" in err
                ):
                    if diagnostic_report:
                        print(f"[WARN] Skipping population '{pop}' (invalid group composition: {err.splitlines()[0]})")
                    results_rows.append([pop, n_case, n_ctrl, n_deg, tested_genes])
                    if progress_callback is not None:
                        progress_callback()
                    continue
                else:
                    raise

        names_idx = pd.Index(names).astype(str)
        fdr_series = pd.Series(np.asarray(fdr, dtype=float), index=names_idx)
        log2fc_series = pd.Series(np.asarray(log2fc, dtype=float), index=names_idx)
        pvals_series = pd.Series(np.asarray(pvals_series, dtype=float), index=names_idx)

        df = pd.DataFrame(
            {
                "gene": names_idx,
                "log2fc": log2fc_series.values,
                "fdr": fdr_series.values,
                "pval": pvals_series.values,
            }
        )

        if "gene_symbols" in pop_data.var.columns:
            id_map = pop_data.var["gene_symbols"].astype(str).to_dict()
            df["gene"] = df["gene"].map(lambda g: id_map.get(g, g))
            df["gene"] = df["gene"].astype(str)

        df["population"] = pop
        df["case_label"] = case_label
        df["control_label"] = control_label
        df["n_case"] = n_case
        df["n_control"] = n_ctrl

        log2fc_values = df["log2fc"].to_numpy(dtype=float)
        fdr_values = df["fdr"].to_numpy(dtype=float)
        pvals_values = df["pval"].to_numpy(dtype=float)

        if use_rawp:
            if diagnostic_report:
                print(f"[INFO] Using raw p-values for significance (alpha={alpha})")
            p_base = pvals_values
        else:
            p_base = fdr_values

        # --- Correct fold computation: true mean-based log2 fold (per gene across cells) ---
        corrected_stats = _compute_pseudobulk_log2fc(two, covariate_col, case_label, control_label)
        if not corrected_stats.empty:
            all_fold_values[str(pop)] = corrected_stats["log2fc"]
            updated_fc = df["gene"].map(corrected_stats["log2fc"])
            df.loc[updated_fc.notna(), "log2fc"] = updated_fc[updated_fc.notna()]

            case_map = corrected_stats.get("case_mean_expr", corrected_stats.get("case_mean_log2", corrected_stats.get("case_mean")))
            ctrl_map = corrected_stats.get("control_mean_expr", corrected_stats.get("control_mean_log2", corrected_stats.get("control_mean")))
            df["case_mean_expr"] = df["gene"].map(case_map) if case_map is not None else np.nan
            df["control_mean_expr"] = df["gene"].map(ctrl_map) if ctrl_map is not None else np.nan
            if "fold_status" in corrected_stats:
                df["fold_status"] = df["gene"].map(corrected_stats["fold_status"])
                df["case_mean_linear"] = df["gene"].map(corrected_stats["case_mean_linear"])
                df["control_mean_linear"] = df["gene"].map(corrected_stats["control_mean_linear"])
        else:
            if diagnostic_report:
                print(f"[WARN] No corrected fold-change computed for population {pop} (insufficient data).")
            df["case_mean_expr"] = np.nan
            df["control_mean_expr"] = np.nan

        # Apply DEG significance filtering using the final reported log2 fold-change.
        final_log2fc_values = df["log2fc"].to_numpy(dtype=float)
        sig = (np.abs(final_log2fc_values) > np.log2(float(fc_thresh))) & (p_base < float(alpha))
        deg_names = pd.Index(df["gene"])[sig]
        n_deg = int(sig.sum())

        if diagnostic_report:
            # --- DEBUGGING: PROSER2 in AT1 ---
            if str(pop) == "AT1" and "PROSER2" in df["gene"].values:
                row = df.loc[df["gene"] == "PROSER2"].iloc[0]
                print("\n[DEBUG] PROSER2 in AT1:")
                print(f"  log2FC: {row['log2fc']:.3f}")
                print(f"  FDR: {row['fdr']:.3e}")
                print(f"  case/control: {row['case']} vs {row['control']}")
                print(f"  n_case={row['n_case']}, n_control={row['n_control']}")

        # --- Optional debugging ---
        fold_value_check = False
        if fold_value_check:
            gene = "SLC39A8"
            debug_population = "AT1"

            print("\n[DEBUG] Fold check active")
            print(f"[DEBUG] Current population: '{pop}'")
            print(f"[DEBUG] corrected_fc index (first 5): {list(corrected_fc.index[:5])}")

            gene_matches = [g for g in corrected_fc.index if gene.lower() in g.lower()]
            pop_match = debug_population.lower() in str(pop).lower()

            if pop_match and len(gene_matches) > 0:
                g = gene_matches[0]
                print(f"\n[DEBUG] {g} in {pop}")
                print(f"[DEBUG] Control mean = {mean_ctrl.loc[g]:.3f}")
                print(f"[DEBUG] Case mean = {mean_case.loc[g]:.3f}")
                print(f"[DEBUG] log2FC = {corrected_fc.loc[g]:.3f}")
            else:
                print(f"[DEBUG] No direct match found — pop_match={pop_match}, gene_match_count={len(gene_matches)}")


        per_pop_de[str(pop)] = df.set_index("gene")
        # detailed only for DEGs

        # deg_names came from this same frame after its identifier mapping.
        # Hash membership once instead of scanning the full edge panel twice
        # for every significant feature (quadratic on wide GRN matrices).
        if len(deg_names):
            long_stats.append(df[df["gene"].isin(deg_names)].copy())

        # Count only genes with valid (finite) t-values or fdr for tested genes
        tested_genes = int(adata.uns.get(f"tested_genes_{pop}", df["fdr"].notna().sum()))
        results_rows.append([pop, n_case, n_ctrl, n_deg, tested_genes])

        # --- progress update for this finished population ---
        if progress_callback is not None:
            progress_callback()



    summary = pd.DataFrame(results_rows,
                           columns=["population", "n_case", "n_control", "num_DEG", "tested_genes"])
    detailed = pd.concat(long_stats, axis=0) if len(long_stats) > 0 else pd.DataFrame(
        columns=[
            "gene",
            "population",
            "log2fc",
            "fdr",
            "pval",
            "case",
            "control",
            "n_case",
            "n_control",
            "case_mean_expr",
            "control_mean_expr",
        ]
    )

    # Pooled overall test pO (all cells case vs control, regardless of population)
    pooled = sub
    if stage_callback is not None:
        stage_callback(phase="pooled", label="", completed=0, total=1)
    # Ensure both groups present
    gvc = pooled.obs[covariate_col].value_counts()
    if int(gvc.get(case_label, 0)) >= min_cells and int(gvc.get(control_label, 0)) >= min_cells:
        try:
            if method == "scanpy":
                # Single-cell mode
                names_o, fdr_o, log2fc_o = _rank_genes_scanpy(pooled, covariate_col, case_label, control_label, method)
                pooled_overall = pd.DataFrame({
                    "gene": names_o.values,
                    "log2fc": log2fc_o.values,
                    "fdr": fdr_o.values
                }).set_index("gene")
            else:
                # Pseudobulk mode
                df_o, _ = _moderated_t_test(pooled, covariate_col, case_label, control_label, "pooled_overall", store_full_log=False)
                pooled_overall = df_o.set_index("gene")[["log2fc", "fdr"]]
        except Exception as e:
            print(f"[WARN] Overall pooled DE failed: {e}")
            pooled_overall = pd.DataFrame(index=pd.Index([], dtype=str), columns=["log2fc", "fdr"])
    else:
        print("[WARN] Overall pooled DE skipped due to insufficient cells.")
        pooled_overall = pd.DataFrame(index=pd.Index([], dtype=str), columns=["log2fc", "fdr"])


    pop_order = populations
    top_patterns = _top_coreg_patterns(per_pop_de, pop_order, alpha, use_rawp, stage_callback=stage_callback)

    # For each top pattern, pool those populations and compute pooled DE -> p(co-reg)
    coreg_tables = []
    for pattern_number, pat in enumerate(top_patterns):
        if stage_callback is not None:
            stage_callback(phase="coreg", label="", completed=pattern_number, total=len(top_patterns))
        idx_pops = [i for i, v in enumerate(pat) if v != 0]
        if len(idx_pops) == 0:
            continue
        pops_sel = [pop_order[i] for i in idx_pops]

        mask_case = (sub.obs[covariate_col] == case_label) & (sub.obs[population_col].isin(pops_sel))
        mask_ctrl = (sub.obs[covariate_col] == control_label) & (sub.obs[population_col].isin(pops_sel))
        if int(mask_case.sum()) < min_cells or int(mask_ctrl.sum()) < min_cells:
            continue
        pooled_pat = sub[mask_case | mask_ctrl]
        coreg_name = _pattern_to_label(pat, pop_order)
        try:
            if method == "scanpy":
                names_c, fdr_c, log2fc_c, pvals_c = _rank_genes_scanpy(
                    pooled_pat, covariate_col, case_label, control_label, method
                )
                dfc = pd.DataFrame({
                    "gene": names_c.values,
                    "log2fc": log2fc_c.values,
                    "fdr": fdr_c.values,
                    "pval": pvals_c.values,
                })
            else:
                dfc, _ = _moderated_t_test(pooled_pat, covariate_col, case_label, control_label, coreg_name, store_full_log=False)
                keep_cols = [c for c in ["gene", "log2fc", "fdr", "pval"] if c in dfc.columns]
                dfc = dfc.loc[:, keep_cols]
            if diagnostic_report:
                print(f"[DEBUG] Co-reg pattern '{coreg_name}' using pops {pops_sel} "
                      f"(n_case={int(mask_case.sum())}, n_ctrl={int(mask_ctrl.sum())})")
            dfc["pattern"] = coreg_name
            coreg_tables.append(dfc)
        except Exception as e:
            print(f"[WARN] Co-reg pooled DE failed for pattern {pat} ({coreg_name}): {e}")
            if diagnostic_report:
                print(f"[DEBUG] Failed co-reg pops: {pops_sel}")


    coreg_df = pd.concat(coreg_tables, axis=0) if len(coreg_tables) > 0 else pd.DataFrame(
        columns=["gene", "log2fc", "fdr", "pattern"]
    )

    assigned = _assign_de_groups(detailed, per_pop_de, pop_order, pooled_overall, coreg_df, alpha, fc_thresh,
                                 use_rawp, stage_callback=stage_callback)

    # Aggregate outputs
    if stage_callback is not None:
        stage_callback(phase="assembling", label="", completed=0, total=1)
    de_store = {
        "summary_per_population": summary,
        "detailed_deg": detailed,
        "pooled_overall": pooled_overall,
        "coreg_pooled": coreg_df,
        "assigned_groups": assigned,
        "population_order": pop_order,
        "case_label": str(case_label),
        "control_label": str(control_label),
        "method": str(method),
        "alpha": float(alpha),
        "fc_thresh": float(fc_thresh),
        "min_cells_per_group": int(min_cells),
        "per_population_deg": {k: v.copy() for k, v in per_pop_de.items()},
    }
    from .imputed_scale import uses_imputed_scale, fold_convention
    if uses_imputed_scale(adata):
        de_store["prediction_scale"] = fold_convention(adata)

    # --- NEW: build a complete fold-change matrix from per-population stored vectors ---
    try:
        if len(all_fold_values) > 0:
            fold_matrix = pd.DataFrame(all_fold_values)
        else:
            fold_matrix = pd.DataFrame(adata.uns.get("full_log2fc", {}))
        pop_order = de_store.get("population_order", list(fold_matrix.columns))
        fold_matrix = fold_matrix.reindex(columns=[str(p) for p in pop_order if str(p) in fold_matrix.columns])
        fold_matrix.index = fold_matrix.index.astype(str)
        de_store["fold_matrix"] = fold_matrix
        if diagnostic_report:
            print(f"[DEBUG] fold_matrix built: {fold_matrix.shape[0]} genes × {fold_matrix.shape[1]} populations")
    except Exception as e:
        print(f"[WARN] fold_matrix assembly failed: {e}")

    # Preserve lineage order from input AnnData so downstream heatmap can access it
    lineage_order = _extract_lineage_order(adata, population_col)
    if lineage_order is not None:
        de_store["lineage_order"] = lineage_order
        # print(f"[INFO] Preserved lineage_order in de_store (n={len(lineage_order)}).")

    de_store["use_rawp"] = bool(use_rawp)

    # Ensure progress bar completes at the end
    if progress_callback is not None:
        progress_callback()

    return de_store


# -------------------- Step 5: Heatmap (fixed order), TSV ------------------- #

def build_fixed_order_heatmap(
    de_store,
    outdir,
    population_col,
    fc_thresh,
    heatmap_png,
    heatmap_tsv,
    goelite_payload=None,
    show_go_terms=False,
    goelite_max_terms=30,
    goelite_pattern_path=None,
    ax=None,
    vector=False,
):
    """
    Build a fixed-order heatmap of log2 fold-changes for all populations,
    restricted to genes significant in any local comparison.
    Global and co-regulated genes are included only if also local-significant.
    Ordering:
      1) Global up/down (ranked by p ascending)
      2) Co-regulated up/down (ranked by p ascending; patterns with more locals first)
      3) Local up/down per population (ranked by p ascending)
    vector=True draws the matrix and the row/column colour bars as vector cells (pcolormesh) instead of an
    embedded image (imshow). ax= draws into the caller's axes and leaves saving the figure to the caller (the
    heatmap TSV is still written); it cannot be combined with GO term panels.
    """
    external_ax = ax is not None
    if external_ax and show_go_terms:
        raise ValueError("ax= cannot be combined with show_go_terms")

    assigned = de_store["assigned_groups"]
    detailed = de_store["detailed_deg"]
    use_rawp = bool(de_store.get("use_rawp", False))
    alpha = float(de_store.get("alpha", 0.05))

    if use_rawp and "pval" in detailed.columns:
        detailed["sig_metric"] = detailed["pval"]
        print(f"[INFO] Heatmap using raw p-values (alpha={alpha}) for inclusion.")
    else:
        detailed["sig_metric"] = detailed["fdr"]
        print(f"[INFO] Heatmap using FDR (alpha={alpha}) for inclusion.")


    pop_order = de_store["population_order"]
    pooled_overall = de_store.get("pooled_overall", pd.DataFrame())
    coreg_df = de_store.get("coreg_pooled", pd.DataFrame())

    lineage_order = None
    lineage_source = None
    if "lineage_order" in de_store:
        try:
            lineage_order = _validate_lineage_order_candidates(de_store["lineage_order"], pop_order, population_col)
            lineage_source = "de_store"
            print(f"[DEBUG] de_store lineage_order present: {de_store['lineage_order']}")
        except ValueError as exc:
            print(f"[WARN] Stored lineage_order mismatch for '{population_col}': {exc}")
    elif "adata" in de_store and hasattr(de_store["adata"], "uns") and "lineage_order" in de_store["adata"].uns:
        print(f"[DEBUG] adata.uns keys: {list(de_store['adata'].uns.keys())}")
        try:
            lineage_order = _validate_lineage_order_candidates(
                de_store["adata"].uns["lineage_order"], pop_order, population_col
            )
            lineage_source = "adata.uns"
        except ValueError as exc:
            print(f"[WARN] lineage_order from embedded adata mismatched for '{population_col}': {exc}")

    if assigned.empty or detailed.empty:
        print("[WARN] No DEGs to plot heatmap.")
        return None, None

    # ------------------------- 1. Identify local-significant genes ------------------------- #
    local_genes = set(assigned.loc[assigned["group"] == "local", "gene"])
    global_genes = set(assigned.loc[assigned["group"] == "global", "gene"])
    coreg_genes = set(assigned.loc[assigned["group"] == "co-regulated", "gene"])
    print(f"[DEBUG] Heatmap gene group counts -> local: {len(local_genes)}, global: {len(global_genes)}, co-reg: {len(coreg_genes)}")

    include_genes = set(assigned["gene"])
    if len(include_genes) == 0:
        print("[WARN] Assigned groups empty; falling back to detailed DEG table.")
        include_genes = set(detailed["gene"])
        if len(include_genes) == 0:
            print("[ERROR] Detailed DEG table empty; skipping heatmap.")
            return None, None
    print(f"[DEBUG] Heatmap include_genes count: {len(include_genes)}")

    # ------------------------- 2. Build log2FC matrix using full fold_matrix ------------------------- #
    if "fold_matrix" not in de_store:
        print("[WARN] fold_matrix not found; defaulting to partial DE table values.")
        fold_df = pd.DataFrame(index=sorted(include_genes))
        for pop in pop_order:
            dfp = detailed[detailed["population"] == str(pop)].set_index("gene")
            fold_df[pop] = dfp["log2fc"].reindex(fold_df.index)
    else:
        full_fold = de_store["fold_matrix"].copy()
        fold_df = full_fold.loc[full_fold.index.intersection(sorted(include_genes))]

    fold_df = fold_df.astype(float)
    print(f"[DEBUG] fold_df shape after filtering: {fold_df.shape[0]} genes × {fold_df.shape[1]} populations")
    extra_genes = [g for g in detailed["gene"].astype(str).unique() if g not in fold_df.index]
    if extra_genes:
        print(f"[DEBUG] Adding {len(extra_genes)} genes absent from fold_df via detailed DEG table.")
        pivot_col = "population" if "population" in detailed.columns else "population_or_pattern"
        extra_matrix = detailed[detailed["gene"].isin(extra_genes)].pivot_table(
            index="gene", columns=pivot_col, values="log2fc", fill_value=0.0
        )
        fold_df = pd.concat([fold_df, extra_matrix], axis=0)

    # ------------------------- 3. Ranking logic ------------------------- #
    global_hits = assigned.loc[assigned["group"] == "global"].copy()
    coreg_hits = assigned.loc[assigned["group"] == "co-regulated"].copy()
    local_hits = assigned.loc[assigned["group"] == "local"].copy()

    def split_up_down(df):
        up = df[df["key_log2fc"] > 0].sort_values("key_p", ascending=True)
        down = df[df["key_log2fc"] < 0].sort_values("key_p", ascending=True)
        return up, down

    # (1) Global: up then down
    g_up, g_down = split_up_down(global_hits)

    # (2) Co-regulated: order patterns by number of local pops represented
    if not coreg_hits.empty:
        coreg_hits["pattern_size"] = coreg_hits["population_or_pattern"].str.count("__") + 1
        # group_coreg_by_pattern keeps each pattern's rows together (one white separator per pattern); the default
        # order interleaves patterns of equal size and draws a separator between most rows when patterns are many
        if de_store.get("group_coreg_by_pattern"):
            coreg_hits = coreg_hits.sort_values(["pattern_size", "population_or_pattern", "key_p"],
                                                ascending=[False, True, True])
        else:
            coreg_hits = coreg_hits.sort_values(["pattern_size", "key_p"], ascending=[False, True])
    c_up, c_down = split_up_down(coreg_hits)
    if de_store.get("group_coreg_by_pattern") and not coreg_hits.empty:
        # split_up_down orders by P only; keep each pattern's rows together instead
        keys, asc = ["pattern_size", "population_or_pattern", "key_p"], [False, True, True]
        c_up, c_down = c_up.sort_values(keys, ascending=asc), c_down.sort_values(keys, ascending=asc)

    # (3) Local: for each population in order, up then down by p-value
    # Build filtered lists now so block sizes reflect rows actually present in fold_df
    g_up_list   = [g for g in g_up["gene"].tolist()   if g in fold_df.index]
    g_down_list = [g for g in g_down["gene"].tolist() if g in fold_df.index]

    # (2) Co-regulated (already sorted above)
    c_up_list = []
    c_up_labels = []
    for _, row in c_up.iterrows():
        gene = str(row["gene"])
        if gene not in fold_df.index:
            continue
        pattern = str(row.get("population_or_pattern", "")).replace(":", "_")
        if pattern:
            label = f"coreg_{pattern}__up"
        else:
            label = "coreg__up"
        c_up_list.append(gene)
        c_up_labels.append(label)

    c_down_list = []
    c_down_labels = []
    for _, row in c_down.iterrows():
        gene = str(row["gene"])
        if gene not in fold_df.index:
            continue
        pattern = str(row.get("population_or_pattern", "")).replace(":", "_")
        if pattern:
            label = f"coreg_{pattern}__down"
        else:
            label = "coreg__down"
        c_down_list.append(gene)
        c_down_labels.append(label)

    # (3) Local per-pop up/down — now ordered by lineage_order if available
    ordered_local_genes = []
    local_block_sizes = []
    local_gene_blocks = []

    # Use lineage-based order for populations if available
    lineage_for_local = lineage_order if lineage_order is not None else pop_order
    lineage_for_local = [p for p in lineage_for_local if p in pop_order]
    if diagnostic_report:
        print(f"[DEBUG] lineage_for_local: {lineage_for_local}")

    for pop in lineage_for_local:
        sub = local_hits[local_hits["population_or_pattern"] == str(pop)]
        u, d = split_up_down(sub)
        u_list = [g for g in u["gene"].tolist() if g in fold_df.index]
        d_list = [g for g in d["gene"].tolist() if g in fold_df.index]
        ordered_local_genes.extend(u_list + d_list)
        local_block_sizes.append(len(u_list))  # up genes for this pop
        local_block_sizes.append(len(d_list))  # down genes for this pop
        pop_label = str(pop).replace(":", "_")
        local_gene_blocks.append((pop_label, u_list, d_list))

    # Combine master order: global → coreg → local
    ordered_genes = g_up_list + g_down_list + c_up_list + c_down_list + ordered_local_genes

    print(f"[DEBUG] Heatmap ordered gene block sizes -> global_up:{len(g_up_list)}, global_down:{len(g_down_list)}, "
          f"coreg_up:{len(c_up_list)}, coreg_down:{len(c_down_list)}, local_total:{len(ordered_local_genes)}")

    extra_genes = [g for g in fold_df.index if g not in ordered_genes]
    if extra_genes:
        print(f"[DEBUG] Appending {len(extra_genes)} unassigned genes to heatmap order.")
        ordered_genes.extend(extra_genes)

    if len(ordered_genes) == 0:
        print("[WARN] No ordered genes found after block assembly; falling back to top genes by significance.")
        fallback = (
            detailed.sort_values("sig_metric", ascending=True)
            .drop_duplicates(subset=["gene"])
            .head(min(200, len(detailed)))
        )
        ordered_genes = fallback["gene"].tolist()
        pivot_col = "population" if "population" in detailed.columns else "population_or_pattern"
        fold_df = detailed.pivot_table(index="gene", columns=pivot_col, values="log2fc", fill_value=0.0)
        fold_df = fold_df.loc[ordered_genes]
        fold_df = fold_df.reindex(columns=[col for col in pop_order if col in fold_df.columns])
        g_up_list, g_down_list, c_up_list, c_down_list = [], [], [], []
        ordered_local_genes = ordered_genes
        block_breaks = []
        local_block_sizes = [len(ordered_genes)]
        extra_genes = []
        local_gene_blocks = []
        print(f"[INFO] Heatmap fallback selected {len(ordered_genes)} genes.")

    # Compute horizontal block boundaries (end indices of each block)
    block_breaks = []
    cursor = 0
    # Global blocks
    if len(g_up_list) > 0:
        cursor += len(g_up_list); block_breaks.append(cursor)
    if len(g_down_list) > 0:
        cursor += len(g_down_list); block_breaks.append(cursor)
    # Co-reg blocks
    if len(c_up_list) > 0:
        cursor += len(c_up_list); block_breaks.append(cursor)
    if len(c_down_list) > 0:
        cursor += len(c_down_list); block_breaks.append(cursor)
    # Local blocks (up then down for each population in pop_order)
    for sz in local_block_sizes:
        if sz > 0:
            cursor += sz
            block_breaks.append(cursor)

    if extra_genes:
        cursor += len(extra_genes)
        block_breaks.append(cursor)

    # Assign row clusters to match cellHarmony differential groups/patterns
    row_clusters = []
    row_clusters.extend(["coreg_global__up"] * len(g_up_list))
    row_clusters.extend(["coreg_global__down"] * len(g_down_list))
    row_clusters.extend(c_up_labels)
    row_clusters.extend(c_down_labels)
    for pop, u_list, d_list in local_gene_blocks:
        row_clusters.extend([f"{pop}__up"] * len(u_list))
        row_clusters.extend([f"{pop}__down"] * len(d_list))
    if extra_genes:
        row_clusters.extend(["unassigned"] * len(extra_genes))
    if len(row_clusters) != len(ordered_genes):
        row_clusters = ["unassigned"] * len(ordered_genes)

    # Recompute boundaries to align with row cluster labels
    block_breaks = []
    for idx in range(1, len(row_clusters)):
        if row_clusters[idx] != row_clusters[idx - 1]:
            block_breaks.append(idx)

    # Reorder the matrix rows by the final order
    fold_df = fold_df.loc[ordered_genes]
    if len(row_clusters) != len(fold_df):
        if len(row_clusters) > len(fold_df):
            row_clusters = row_clusters[: len(fold_df)]
        else:
            row_clusters = row_clusters + ["unassigned"] * (len(fold_df) - len(row_clusters))
        block_breaks = []
        for idx in range(1, len(row_clusters)):
            if row_clusters[idx] != row_clusters[idx - 1]:
                block_breaks.append(idx)

    # ------------------------- 4. Apply lineage order if available ------------------------- #
    if lineage_order is not None:
        # --- Reorder strictly by lineage_order but keep only populations with DE results ---
        existing_pops = [p for p in lineage_order if p in fold_df.columns]
        missing_pops = [p for p in lineage_order if p not in fold_df.columns]
        print(f"[DEBUG] Existing pops for lineage order: {existing_pops}")
        #print(f"[DEBUG] Missing pops: {missing_pops}")
        if lineage_source:
            print(f"[INFO] Using lineage order from {lineage_source} (n={len(lineage_order)}).")
        else:
            print(f"[INFO] Using lineage order (n={len(lineage_order)}).")
        if missing_pops:
            print(f"[WARN] {len(missing_pops)} lineage populations missing from DE results: {missing_pops}")
        if existing_pops:
            fold_df = fold_df.reindex(columns=existing_pops)
            print(f"[INFO] Reordered heatmap columns by lineage_order (n={len(existing_pops)}).")
            #print(f"[DEBUG] fold_df columns after reorder: {list(fold_df.columns)}")
        else:
            print("[WARN] No matching lineage_order populations found in DE matrix; keeping default order.")
    else:
        print("[WARN] lineage_order not found in de_store or adata; keeping existing column order.")
        #print(f"[DEBUG] pop_order: {pop_order}")
        #print(f"[DEBUG] fold_df columns: {list(fold_df.columns)}")

    # ------------------------- 4. Export TSV ------------------------- #
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    heatmap_path = os.path.join(outdir, heatmap_tsv)

    # --- Ensure heatmap.tsv follows lineage_order exactly as the plotted heatmap ---
    if pop_order and all(p in fold_df.columns for p in pop_order):
        fold_df = fold_df.loc[:, [p for p in pop_order if p in fold_df.columns]]
    else:
        print("[WARN] lineage_order incomplete or missing columns; using current order.")
        print(f"[DEBUG] pop_order when writing TSV: {pop_order}")
        print(f"[DEBUG] fold_df columns when writing TSV: {list(fold_df.columns)}")

    heatmap_export = fold_df.copy()
    heatmap_export.index = [f"{c}:{g}" for c, g in zip(row_clusters, heatmap_export.index)]
    heatmap_export.columns = [f"{c}:{c}" for c in heatmap_export.columns]
    heatmap_export.to_csv(heatmap_path, sep="\t")
    print("[INFO] Wrote heatmap matrix TSV: {}".format(heatmap_path))


    # ------------------------- 5. Draw heatmap ------------------------- #
    go_terms_map = {}
    cluster_ranges = []
    pattern_rows = []
    if show_go_terms and goelite_payload and goelite_payload.get("runner") and goelite_payload.get("prepared"):
        runner = goelite_payload["runner"]
        prepared = goelite_payload["prepared"]
        cluster_gene_map = collections.OrderedDict()
        for gene, cluster in zip(ordered_genes, row_clusters):
            cluster_gene_map.setdefault(cluster, []).append(gene)

        current_cluster = None
        start = 0
        for idx, cluster in enumerate(row_clusters):
            if cluster != current_cluster:
                if current_cluster is not None:
                    cluster_ranges.append((current_cluster, start, idx))
                current_cluster = cluster
                start = idx
        if current_cluster is not None:
            cluster_ranges.append((current_cluster, start, len(row_clusters)))

        for cluster, genes in cluster_gene_map.items():
            if str(cluster) == "unassigned":
                continue
            if not genes:
                continue
            results = runner.run_prepared(genes, prepared, apply_prioritization=True)
            if not results:
                continue
            selected = [res for res in results if res.selected]
            if not selected:
                selected = results
            selected.sort(key=lambda res: (res.p_value, -abs(res.z_score)))
            term_hits = []
            query_map = {}
            for gene in genes:
                key = str(gene).upper()
                if key not in query_map:
                    query_map[key] = gene
            query_upper = set(query_map.keys())
            for res in selected:
                node = runner.go_tree.get(res.term_id)
                name = node.name if node else ""
                namespace = node.namespace if node else ""
                if namespace and namespace.lower() != "biological_process":
                    continue
                if name:
                    term_hits.append((name, res.p_value))
                if goelite_pattern_path:
                    term_genes = prepared.term_genes.get(res.term_id, set())
                    overlap_upper = query_upper & term_genes
                    overlap_genes = sorted(
                        query_map[key] for key in overlap_upper if key in query_map
                    )
                    pattern_rows.append(
                        {
                            "cluster": str(cluster),
                            "term_id": res.term_id,
                            "term_name": name,
                            "namespace": namespace,
                            "p_value": res.p_value,
                            "fdr": res.fdr,
                            "z_score": res.z_score,
                            "overlap": res.overlap,
                            "term_genes": res.total_genes,
                            "query_size": len(query_upper),
                            "selected": res.selected,
                            "overlap_genes": ",".join(overlap_genes),
                        }
                    )
            if term_hits:
                go_terms_map[str(cluster)] = term_hits

        if goelite_pattern_path and pattern_rows:
            out_dir = os.path.dirname(goelite_pattern_path)
            if out_dir:
                os.makedirs(out_dir, exist_ok=True)
            columns = [
                "cluster",
                "term_id",
                "term_name",
                "namespace",
                "p_value",
                "fdr",
                "z_score",
                "overlap",
                "term_genes",
                "query_size",
                "selected",
                "overlap_genes",
            ]
            out_df = pd.DataFrame(pattern_rows, columns=columns)
            out_df.sort_values(["cluster", "fdr", "p_value"], inplace=True)
            out_df.to_csv(goelite_pattern_path, sep="\t", index=False)
            print(f"[INFO] GO-Elite pattern results written to: {goelite_pattern_path}")

    def YellowBlackSky():
        cdict = {
            'red':   [(0.0, 0.0, 0.0), (0.5, 0.0, 0.1), (1.0, 1.0, 1.0)],
            'green': [(0.0, 0.0, 0.8), (0.5, 0.1, 0.0), (1.0, 1.0, 1.0)],
            'blue':  [(0.0, 0.0, 1.0), (0.5, 0.1, 0.0), (1.0, 0.0, 0.0)]
        }
        return LinearSegmentedColormap('YellowBlackSky', cdict)

    cmap = YellowBlackSky()
    # value_limit / value_label / title_prefix let a non-log2FC store (e.g. splicing dPSI) reuse this heatmap
    vmax = float(de_store["value_limit"]) if de_store.get("value_limit") else max(1.0, np.log2(float(fc_thresh)) * 1.5)
    vmin = -vmax

    fixed_height = 4.2  # preserve the original working height
    fixed_width = 7.5
    ax_labels = None
    if external_ax:
        fig = ax.figure
        ax_terms = None
    elif show_go_terms:
        fig = plt.figure(figsize=(fixed_width, fixed_height))
        plot_top = 0.78
        plot_bottom = 0.10
        gs = fig.add_gridspec(
            1,
            3,
            width_ratios=[0.35, 0.50, 0.15],
            wspace=0.0,
            left=0.08,
            right=0.98,
            top=plot_top,
            bottom=plot_bottom,
        )
        ax_terms = fig.add_subplot(gs[0, 0], sharey=None)
        ax = fig.add_subplot(gs[0, 1], sharey=ax_terms)
        ax_labels = fig.add_subplot(gs[0, 2], sharey=ax)
    else:
        fig = plt.figure(figsize=(fixed_width, fixed_height))
        ax = plt.gca()
        ax_terms = None

    # --- FIX: remove white space caused by NaN folds in missing populations ---
    # Fill NaN with 0 (neutral fold) so heatmap renders continuously
    # Do NOT reorder by pop_order again; preserve lineage_order from above
    fold_df = fold_df.replace([np.inf, -np.inf], np.nan).fillna(0.0)

    from matplotlib import colors
    from matplotlib.colors import ListedColormap
    from mpl_toolkits.axes_grid1 import make_axes_locatable
    from mpl_toolkits.axes_grid1.inset_locator import inset_axes

    # --- Create normalization with custom scaling ---
    norm = colors.Normalize(vmin=vmin, vmax=vmax)

    column_clusters = list(fold_df.columns)

    # --- Draw the heatmap ---
    n_rows, n_cols = fold_df.shape
    if vector:
        # One vector cell per value, with the orientation and extent imshow uses (row 0 at the top).
        im = ax.pcolormesh(np.arange(n_cols + 1) - 0.5, np.arange(n_rows + 1) - 0.5, fold_df.values,
                           cmap=cmap, norm=norm, shading="flat", edgecolors="none", antialiased=False)
        ax.set_xlim(-0.5, n_cols - 0.5)
        ax.set_ylim(n_rows - 0.5, -0.5)
    else:
        im = ax.imshow(
            fold_df.values,
            aspect="auto",
            cmap=cmap,
            norm=norm,
            interpolation="none",
        )

    # --- Add vertical and horizontal white gridlines ---
    for x in range(1, fold_df.shape[1]):
        ax.axvline(x - 0.482, color="white", linewidth=0.39, alpha=0.9)

    for y in block_breaks:
        ax.axhline(y - 0.5, color="white", linewidth=0.35, alpha=0.9)

    ax.set_yticks([])
    ax.set_xticks(np.arange(fold_df.shape[1]))
    x_fontsize = _differential_heatmap_axis_label_fontsize(len(column_clusters), axis="x", labels=column_clusters)
    ax.set_xticklabels(list(fold_df.columns), rotation=45, ha="left", fontsize=x_fontsize)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", bottom=False, top=True, labelbottom=False, labeltop=True, length=0, pad=7.5)
    comparison_label = de_store.get("comparison_label")
    title_prefix = de_store.get("title_prefix", "cellHarmony DE log2FC")
    if comparison_label:
        title_text = "{} ({}) by {}".format(title_prefix, comparison_label, population_col)
    else:
        title_text = "{} ({} vs {}) by {}".format(
            title_prefix, de_store["case_label"], de_store["control_label"], population_col
        )

    if show_go_terms:
        fig.suptitle(title_text, x=0.5, y=0.98, fontsize=10)
    else:
        ax.set_title(title_text)

    column_colors = [plt.get_cmap("tab20")(i % 20) for i in range(len(column_clusters))]
    column_cmap = ListedColormap(column_colors)
    column_to_id = {cluster: idx for idx, cluster in enumerate(column_clusters)}

    row_cluster_order = list(dict.fromkeys(row_clusters))
    row_colors = [plt.get_cmap("tab20b")(i % 20) for i in range(len(row_cluster_order))]
    row_cmap = ListedColormap(row_colors)
    row_to_id = {cluster: idx for idx, cluster in enumerate(row_cluster_order)}
    row_color_map = {cluster: row_colors[row_to_id[cluster]] for cluster in row_cluster_order}

    divider = make_axes_locatable(ax)
    ax_top = divider.append_axes("top", size="1.5%", pad=0.02)
    ax_left = divider.append_axes("left", size="3%", pad=0.025)

    col_ids = np.array([column_to_id[c] for c in column_clusters], dtype=int)[None, :]
    row_ids = np.array([row_to_id.get(c, 0) for c in row_clusters], dtype=int)[:, None]

    if vector:
        ax_top.pcolormesh(np.arange(n_cols + 1) - 0.5, [-0.5, 0.5], col_ids, cmap=column_cmap, shading="flat",
                          edgecolors="none", antialiased=False)
        ax_top.set_xlim(-0.5, n_cols - 0.5)
        ax_top.set_ylim(0.5, -0.5)
    else:
        ax_top.imshow(col_ids, aspect="auto", cmap=column_cmap, interpolation="none")
    ax_top.set_xticks([])
    ax_top.set_yticks([])
    ax_top.set_ylabel("")

    if vector:
        ax_left.pcolormesh([-0.5, 0.5], np.arange(n_rows + 1) - 0.5, row_ids, cmap=row_cmap, shading="flat",
                           edgecolors="none", antialiased=False)
        ax_left.set_xlim(-0.5, 0.5)
        ax_left.set_ylim(n_rows - 0.5, -0.5)
    else:
        ax_left.imshow(row_ids, aspect="auto", cmap=row_cmap, interpolation="none")
    ax_left.set_xticks([])
    ax_left.set_yticks([])
    ax_left.set_xlabel("")
    if ax_terms is not None and ax_labels is not None:
        fig.canvas.draw()
        heatmap_bbox = ax.get_position()
        ax_terms.set_position([ax_terms.get_position().x0, heatmap_bbox.y0, ax_terms.get_position().width, heatmap_bbox.height])
        ax_labels.set_position([ax_labels.get_position().x0, heatmap_bbox.y0, ax_labels.get_position().width, heatmap_bbox.height])

    if ax_terms is not None:
        ax_terms.set_xlim(0, 1)
        ax_terms.set_ylim(ax.get_ylim())
        ax_terms.set_xticks([])
        ax_terms.set_yticks([])
        ax_terms.axis("off")
        ax_terms.patch.set_alpha(0.0)

        fig.canvas.draw()
        axis_height_px = ax.get_window_extent().height
        axis_width_px = ax_terms.get_window_extent().width
        row_height_px = axis_height_px / max(1, len(row_clusters))
        text_x = 0.96

        def _format_pvalue(pvalue):
            try:
                pval = float(pvalue)
            except Exception:
                return "p=NA"
            if pval < 1e-3:
                return "p={:.1e}".format(pval)
            return "p={:.3f}".format(pval)

        go_term_font_size = 4
        go_term_spacing_px = max(10.0, go_term_font_size * fig.dpi / 72.0 * 3.0)
        # Adjust spacing based on total genes to keep cluster density comparable.
        gene_scale = max(1.0, len(row_clusters) / 600.0)
        min_rows_per_term = max(1.0, go_term_spacing_px / max(1.0, row_height_px))
        min_rows_per_term *= gene_scale

        cluster_entries = []
        for cluster, start, end in cluster_ranges:
            terms = go_terms_map.get(str(cluster), [])
            block_height = max(1, end - start)
            slot_count = max(1, int(block_height / max(1.0, min_rows_per_term)))
            max_terms = min(len(terms), slot_count)
            if goelite_max_terms:
                max_terms = min(max_terms, goelite_max_terms)
            terms = terms[:max_terms] if terms else []
            cluster_entries.append(
                {
                    "cluster": cluster,
                    "start": start,
                    "end": end,
                    "block_height": block_height,
                    "terms": terms,
                    "positions": [],
                }
            )

        def _compute_positions(entry):
            terms = entry["terms"]
            if not terms:
                entry["positions"] = []
                return
            block_height = max(1, entry["end"] - entry["start"])
            available_rows = max(1.0, block_height - 1)
            total_height = (len(terms) - 1) * min_rows_per_term if len(terms) > 1 else 0.0
            if total_height > available_rows:
                total_height = available_rows
            top_offset = max(0.0, (available_rows - total_height) / 2.0)
            start_y = entry["start"] + 0.5 + top_offset
            positions = []
            for i in range(len(terms)):
                y = start_y + i * min_rows_per_term
                if y > entry["end"] - 0.5:
                    break
                positions.append(y)
            entry["positions"] = positions

        for entry in cluster_entries:
            _compute_positions(entry)

        for idx in range(1, len(cluster_entries)):
            prev = cluster_entries[idx - 1]
            curr = cluster_entries[idx]
            while prev["positions"] and curr["positions"]:
                prev_last = prev["positions"][-1]
                curr_first = curr["positions"][0]
                if (curr_first - prev_last) >= min_rows_per_term:
                    break
                if prev["block_height"] >= curr["block_height"]:
                    prev["terms"] = prev["terms"][:-1]
                    _compute_positions(prev)
                else:
                    curr["terms"] = curr["terms"][:-1]
                    _compute_positions(curr)

        for entry in cluster_entries:
            if not entry["positions"]:
                continue
            term_color = row_color_map.get(str(entry["cluster"]), "blue")
            for y, (term, pval) in zip(entry["positions"], entry["terms"]):
                term = "{} ({})".format(term, _format_pvalue(pval))
                ax_terms.text(
                    text_x,
                    y,
                    term,
                    transform=ax_terms.get_yaxis_transform(),
                    ha="right",
                    va="center",
                    fontsize=go_term_font_size,
                    color=term_color,
                    clip_on=False,
                )

    cax = inset_axes(
        ax,
        width="35%",
        height="3%",
        loc="lower center",
        bbox_to_anchor=(0.0, -0.06, 1.0, 1.0),
        bbox_transform=ax.transAxes,
        borderpad=0,
    )
    cbar = plt.colorbar(im, cax=cax, orientation="horizontal")
    if vector and getattr(cbar, "solids", None) is not None:
        cbar.solids.set_rasterized(False)  # matplotlib rasterizes colour-bar solids with >= 50 levels
    cbar.ax.set_xlim(vmin, vmax)
    cbar.set_label(de_store.get("value_label", "log2 fold change"), fontsize=6)
    cbar.set_ticks([])
    cbar.ax.text(-0.08, 0.5, f"{vmin:.1f}", ha="right", va="center", transform=cbar.ax.transAxes, fontsize=6)
    cbar.ax.text(1.08, 0.5, f"{vmax:.1f}", ha="left", va="center", transform=cbar.ax.transAxes, fontsize=6)
    cbar.outline.set_linewidth(0.5)

    if ax_labels is not None:
        ax_labels.set_xlim(0, 1)
        ax_labels.set_ylim(ax.get_ylim())
        ax_labels.set_xticks([])
        ax_labels.set_yticks([])
        ax_labels.axis("off")
        ax_labels.patch.set_alpha(0.0)

    first_gene_positions = {}
    for idx, cluster in enumerate(row_clusters):
        if cluster not in first_gene_positions:
            first_gene_positions[cluster] = idx
    fig.canvas.draw()
    if ax_labels is not None:
        label_axis = ax_labels
    else:
        label_axis = ax
    axis_height_px = label_axis.get_window_extent().height
    row_height_px = axis_height_px / max(1, len(row_clusters))
    one_point_rows = (fig.dpi / 72.0) / max(1.0, row_height_px)
    base_label_offset = 0.15
    gene_label_offset = base_label_offset + one_point_rows
    for cluster, pos in first_gene_positions.items():
        gene = fold_df.index[pos]
        if ax_labels is not None:
            label_x = 0.02
            label_y = pos + gene_label_offset
            ax_labels.text(
                label_x,
                label_y,
                gene,
                transform=ax_labels.get_yaxis_transform(),
                ha="left",
                va="center",
                fontsize=4,
                fontstyle="italic",
                clip_on=False,
            )
        else:
            ax.text(
                1.03,
                pos + gene_label_offset,
                gene,
                transform=ax.get_yaxis_transform(),
                ha="left",
                va="center",
                fontsize=6,
                fontstyle="italic",
                clip_on=True,
            )

    if external_ax:
        print(f"[INFO] Drew heatmap into the caller's axes; the caller saves the figure (TSV: {heatmap_path}).")
        return None, heatmap_path

    pdf_path = os.path.join(outdir, heatmap_png)
    base_path, ext = os.path.splitext(pdf_path)
    if ext.lower() != ".pdf":
        pdf_path = base_path + ".pdf"
    png_path = base_path + ".png"
    svg_path = base_path + ".svg"

    # Save high-quality raster and vector outputs
    _suppress_fonttools_logs()
    bbox = None if show_go_terms else "tight"
    plt.savefig(pdf_path, dpi=600, bbox_inches=bbox, pad_inches=0.02, transparent=False)
    plt.savefig(png_path, dpi=300, bbox_inches=bbox, pad_inches=0.02, transparent=False)
    plt.savefig(svg_path, bbox_inches=bbox, transparent=False)

    plt.close(fig)
    print(f"[INFO] Wrote heatmap images: {pdf_path}, {png_path}, {svg_path}")


    return pdf_path, heatmap_path


def _normalize_goelite_species(species):
    if species is None:
        return None
    value = str(species).strip().lower()
    mapping = {
        "hs": "human",
        "human": "human",
        "homo_sapiens": "human",
        "homo sapiens": "human",
        "mm": "mouse",
        "mouse": "mouse",
        "mus_musculus": "mouse",
        "mus musculus": "mouse",
    }
    return mapping.get(value, value)


def _differential_heatmap_axis_label_fontsize(label_count, axis, labels=None):
    label_count = max(1, int(label_count))
    if axis == "x":
        max_label_len = max((len(str(label)) for label in (labels or [])), default=0)
        if label_count <= 6:
            size = 10
        elif label_count <= 12:
            size = 9
        elif label_count <= 20:
            size = 8
        elif label_count <= 28:
            size = 6
        elif label_count <= 40:
            size = 5
        elif label_count <= 64:
            size = 4
        else:
            size = 3
        if max_label_len >= 10:
            size -= 1
        if max_label_len >= 14:
            size -= 1
        return max(3, size)

    if label_count <= 20:
        return 9
    if label_count <= 40:
        return 8
    if label_count <= 80:
        return 7
    if label_count <= 140:
        return 6
    if label_count <= 220:
        return 5
    if label_count <= 320:
        return 4
    return 3

def _is_url(path):
    try:
        from urllib.parse import urlparse
        return urlparse(str(path)).scheme in ("http", "https", "ftp")
    except Exception:
        return False

def _download_goelite_resource(resource, download_dir, filename_hint=None):
    if resource is None or not _is_url(resource):
        return resource
    from urllib.parse import urlparse
    import urllib.request

    parsed = urlparse(str(resource))
    name = filename_hint or os.path.basename(parsed.path) or "goelite_resource"
    os.makedirs(download_dir, exist_ok=True)
    dest = os.path.join(download_dir, name)
    if os.path.isfile(dest) and os.path.getsize(dest) > 0:
        if str(dest).endswith(".gz"):
            try:
                with open(dest, "rb") as handle:
                    magic = handle.read(2)
                if magic != b"\x1f\x8b":
                    print(f"[WARN] GO-Elite cached file is not gzipped: {dest}")
                    os.remove(dest)
                else:
                    return dest
            except Exception:
                pass
        else:
            return dest

    try:
        if parsed.scheme in ("http", "https"):
            request = urllib.request.Request(
                resource,
                headers={"User-Agent": "AltAnalyze3-GoElite/1.0"}
            )
            with urllib.request.urlopen(request) as resp, open(dest, "wb") as out:
                out.write(resp.read())
        else:
            urllib.request.urlretrieve(resource, dest)
    except Exception as exc:
        print(f"[WARN] GO-Elite download failed for {resource}: {exc}")
        return None
    return dest

def _resolve_goelite_target(resource, download_dir, filename_hint=None):
    if resource is None:
        return None, None
    if _is_url(resource):
        try:
            from urllib.parse import urlparse
            parsed = urlparse(str(resource))
            name = filename_hint or os.path.basename(parsed.path) or "goelite_resource"
        except Exception:
            name = filename_hint or "goelite_resource"
        return os.path.join(download_dir, name), resource
    return resource, None

def _prompt_goelite_download(missing):
    if not missing:
        return True
    print("[INFO] GO-Elite resources missing locally:")
    for label, url, dest in missing:
        print(f"  - {label}: {url} -> {dest}")
    if not sys.stdin.isatty():
        print("[WARN] Non-interactive session; skipping GO-Elite download.")
        return False
    resp = input("Download GO-Elite resources now? [y/N]: ").strip().lower()
    return resp in ("y", "yes")

def run_goelite_for_clusters(de_store,
                             background_genes,
                             outdir,
                             comparison_tag,
                             species,
                             obo_path=None,
                             gaf_path=None,
                             cache_dir=None,
                             download_dir=None,
                             min_term_size=5,
                             max_term_size=2000):
    """
    Run GO-Elite enrichment per population cluster and write a combined TSV.
    """
    species_key = _normalize_goelite_species(species)
    if species_key is None:
        print("[INFO] GO-Elite skipped: no species provided.")
        return None

    cluster_gene_map = _build_goelite_cluster_gene_map(de_store)
    if not cluster_gene_map:
        print("[WARN] GO-Elite skipped: no assigned gene clusters found.")
        return None
    print(f"[INFO] GO-Elite: running enrichment for {len(cluster_gene_map)} clusters...")

    if download_dir is None:
        download_dir = os.path.join(outdir, "_goelite_downloads")
    obo_path = _download_goelite_resource(obo_path, download_dir, "go-basic.obo")
    gaf_path = _download_goelite_resource(gaf_path, download_dir, "goa.gaf.gz")

    try:
        print("[INFO] GO-Elite: preparing resources...")
        parsed = prepare_species_resources(
            species_key,
            cache_dir=cache_dir,
            obo_path=obo_path,
            gaf_path=gaf_path,
        )
    except Exception as exc:
        print(f"[WARN] GO-Elite skipped: {exc}")
        return None
    settings = EnrichmentSettings(min_term_size=int(min_term_size), max_term_size=int(max_term_size))
    runner = GOEliteRunner(parsed, settings=settings)

    bg = [str(g) for g in pd.Index(background_genes).dropna().unique().tolist()]
    if not bg:
        print("[WARN] GO-Elite skipped: empty background gene list.")
        return None
    prepared = runner.prepare_background(bg)
    payload = {"runner": runner, "prepared": prepared, "results": None}
    print(f"[INFO] GO-Elite: prepared {len(prepared.term_genes)} terms for testing.")

    rows = []
    go_clusters = list(cluster_gene_map.keys())
    go_pbar = tqdm(
        total=len(go_clusters),
        desc="GO-Elite per cluster",
        ncols=100,
        dynamic_ncols=True,
        position=0,
        leave=True,
        file=sys.stdout,
        disable=False,
    )
    for cluster_name in go_clusters:
        go_pbar.set_postfix_str(str(cluster_name))
        genes = cluster_gene_map.get(cluster_name, [])
        if len(genes) == 0:
            go_pbar.update(1)
            continue

        results = runner.run_prepared(genes, prepared, apply_prioritization=True)
        if not results:
            go_pbar.update(1)
            continue

        query_map = {}
        for gene in genes:
            key = gene.upper()
            if key not in query_map:
                query_map[key] = gene
        query_upper = set(query_map.keys())

        for res in results:
            term_genes = prepared.term_genes.get(res.term_id, set())
            overlap_upper = query_upper & term_genes
            overlap_genes = sorted(
                query_map[key] for key in overlap_upper if key in query_map
            )
            overlap_text = ",".join(overlap_genes)
            node = runner.go_tree.get(res.term_id)
            term_name = node.name if node else ""
            namespace = node.namespace if node else ""
            rows.append({
                "population": str(cluster_name),
                "term_id": res.term_id,
                "term_name": term_name,
                "namespace": namespace,
                "p_value": res.p_value,
                "fdr": res.fdr,
                "z_score": res.z_score,
                "overlap": res.overlap,
                "term_genes": res.total_genes,
                "query_size": len(query_upper),
                "selected": res.selected,
                "overlap_genes": overlap_text,
            })
        go_pbar.update(1)
    go_pbar.close()

    if not rows:
        print("[INFO] GO-Elite produced no results across populations.")
        return payload

    os.makedirs(outdir, exist_ok=True)
    safe_tag = NetPerspective.safe_component(comparison_tag)
    out_path = os.path.join(outdir, f"GOElite_{safe_tag}.tsv")
    columns = [
        "population",
        "term_id",
        "term_name",
        "namespace",
        "p_value",
        "fdr",
        "z_score",
        "overlap",
        "term_genes",
        "query_size",
        "selected",
        "overlap_genes",
    ]
    out_df = pd.DataFrame(rows, columns=columns)
    out_df.sort_values(["population", "fdr", "p_value"], inplace=True)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"[INFO] GO-Elite results written to: {out_path}")
    pdf_path = os.path.join(outdir, f"GOElite_{safe_tag}.pdf")
    written_pdf = write_goelite_scatter_pdf(out_df, pdf_path, title_prefix="GO-Elite")
    if written_pdf is not None:
        print(f"[INFO] GO-Elite PDF written to: {written_pdf}")
    payload["results"] = out_df
    return payload

def _build_goelite_cluster_gene_map(de_store):
    assigned = de_store.get("assigned_groups")
    if assigned is None or assigned.empty:
        return {}

    gene_map = collections.OrderedDict()
    for _, row in assigned.iterrows():
        gene = str(row.get("gene", ""))
        if not gene:
            continue
        group = str(row.get("group", "")).strip().lower()
        pop = str(row.get("population_or_pattern", ""))
        try:
            key_fc = float(row.get("key_log2fc", np.nan))
        except Exception:
            key_fc = np.nan
        if not np.isfinite(key_fc):
            continue

        if group == "global":
            label = "coreg_global__up" if key_fc > 0 else "coreg_global__down"
        elif group == "co-regulated":
            pattern = pop.replace(":", "_")
            if pattern:
                label = f"coreg_{pattern}__up" if key_fc > 0 else f"coreg_{pattern}__down"
            else:
                label = "coreg__up" if key_fc > 0 else "coreg__down"
        elif group == "local":
            label = f"{pop}__up" if key_fc > 0 else f"{pop}__down"
        else:
            label = f"{group}__up" if key_fc > 0 else f"{group}__down"

        genes = gene_map.setdefault(label, [])
        if gene not in genes:
            genes.append(gene)

    return gene_map

def run_goelite_for_clusters_directional(de_store,
                                         background_genes,
                                         outdir,
                                         comparison_tag,
                                         species,
                                         direction,
                                         runner=None,
                                         prepared=None,
                                         obo_path=None,
                                         gaf_path=None,
                                         cache_dir=None,
                                         download_dir=None,
                                         min_term_size=5,
                                         max_term_size=2000):
    """
    Run GO-Elite enrichment per population cluster for up- or down-regulated genes.
    """
    species_key = _normalize_goelite_species(species)
    if species_key is None:
        print("[INFO] GO-Elite skipped: no species provided.")
        return None

    direction = str(direction).strip().lower()
    if direction not in ("up", "down"):
        print(f"[WARN] GO-Elite directional skipped: invalid direction '{direction}'.")
        return None

    from altanalyze3.components.goelite.resources import prepare_species_resources
    from altanalyze3.components.goelite.runner import GOEliteRunner, EnrichmentSettings

    per_pop = de_store.get("per_population_deg", {})
    if not per_pop:
        print("[WARN] GO-Elite skipped: no per-population DEG data found.")
        return None

    if runner is None or prepared is None:
        if download_dir is None:
            download_dir = os.path.join(outdir, "_goelite_downloads")
        obo_path = _download_goelite_resource(obo_path, download_dir, "go-basic.obo")
        gaf_path = _download_goelite_resource(gaf_path, download_dir, "goa.gaf.gz")

        try:
            print("[INFO] GO-Elite: preparing resources...")
            parsed = prepare_species_resources(
                species_key,
                cache_dir=cache_dir,
                obo_path=obo_path,
                gaf_path=gaf_path,
            )
        except Exception as exc:
            print(f"[WARN] GO-Elite skipped: {exc}")
            return None
        settings = EnrichmentSettings(min_term_size=int(min_term_size), max_term_size=int(max_term_size))
        runner = GOEliteRunner(parsed, settings=settings)

        bg = [str(g) for g in pd.Index(background_genes).dropna().unique().tolist()]
        if not bg:
            print("[WARN] GO-Elite skipped: empty background gene list.")
            return None
        prepared = runner.prepare_background(bg)

    use_rawp = bool(de_store.get("use_rawp", False))
    alpha = float(de_store.get("alpha", 0.05))
    fc_thresh = float(de_store.get("fc_thresh", 1.2))
    log2_fc_thresh = np.log2(fc_thresh)

    rows = []
    go_pops = sorted(per_pop.keys())
    go_pbar = tqdm(
        total=len(go_pops),
        desc=f"GO-Elite per population ({direction})",
        ncols=100,
        dynamic_ncols=True,
        position=0,
        leave=True,
        file=sys.stdout,
        disable=False,
    )
    for pop_name in go_pops:
        go_pbar.set_postfix_str(str(pop_name))
        df = per_pop[pop_name].copy()
        if df.empty or "log2fc" not in df.columns:
            go_pbar.update(1)
            continue

        sig_col = "pval" if use_rawp and "pval" in df.columns else "fdr"
        df["log2fc"] = pd.to_numeric(df["log2fc"], errors="coerce")
        df[sig_col] = pd.to_numeric(df[sig_col], errors="coerce")
        if direction == "up":
            sig = (df[sig_col] < alpha) & (df["log2fc"] > log2_fc_thresh)
        else:
            sig = (df[sig_col] < alpha) & (df["log2fc"] < -log2_fc_thresh)
        genes = pd.Index(df.index.astype(str))[sig].unique().tolist()
        if len(genes) == 0:
            go_pbar.update(1)
            continue

        results = runner.run_prepared(genes, prepared, apply_prioritization=True)
        if not results:
            go_pbar.update(1)
            continue

        query_map = {}
        for gene in genes:
            key = gene.upper()
            if key not in query_map:
                query_map[key] = gene
        query_upper = set(query_map.keys())

        for res in results:
            term_genes = prepared.term_genes.get(res.term_id, set())
            overlap_upper = query_upper & term_genes
            overlap_genes = sorted(
                query_map[key] for key in overlap_upper if key in query_map
            )
            node = runner.go_tree.get(res.term_id)
            term_name = node.name if node else ""
            namespace = node.namespace if node else ""
            rows.append({
                "population": str(pop_name),
                "term_id": res.term_id,
                "term_name": term_name,
                "namespace": namespace,
                "p_value": res.p_value,
                "fdr": res.fdr,
                "z_score": res.z_score,
                "overlap": res.overlap,
                "term_genes": res.total_genes,
                "query_size": len(query_upper),
                "selected": res.selected,
                "overlap_genes": ",".join(overlap_genes),
            })
        go_pbar.update(1)
    go_pbar.close()

    if not rows:
        print(f"[INFO] GO-Elite produced no results for {direction}-regulated genes.")
        return None

    os.makedirs(outdir, exist_ok=True)
    safe_tag = NetPerspective.safe_component(comparison_tag)
    out_path = os.path.join(outdir, f"GOElite_{safe_tag}.tsv")
    columns = [
        "population",
        "term_id",
        "term_name",
        "namespace",
        "p_value",
        "fdr",
        "z_score",
        "overlap",
        "term_genes",
        "query_size",
        "selected",
        "overlap_genes",
    ]
    out_df = pd.DataFrame(rows, columns=columns)
    out_df.sort_values(["population", "fdr", "p_value"], inplace=True)
    out_df.to_csv(out_path, sep="\t", index=False)
    print(f"[INFO] GO-Elite {direction}-regulated results written to: {out_path}")
    pdf_path = os.path.join(outdir, f"GOElite_{safe_tag}.pdf")
    written_pdf = write_goelite_scatter_pdf(out_df, pdf_path, title_prefix=f"GO-Elite {direction}")
    if written_pdf is not None:
        print(f"[INFO] GO-Elite {direction}-regulated PDF written to: {written_pdf}")
    return out_df

# ------------------------- Step 6: differentials h5ad ---------------------- #

def write_differentials_only_h5ad(adata, de_store, out_path):
    detailed = de_store["detailed_deg"]
    from .disk_differential import root_and_rows, write_selection
    if root_and_rows(adata) is not None and adata.raw is None:
        selected = adata
        if not detailed.empty:
            keep = np.isin(adata.var_names.astype(str), detailed['gene'].astype(str).unique())
            if keep.any():
                selected = adata[:, keep]
        _sanitize_de_store(de_store)
        uns = dict(adata.uns)
        uns['cellHarmony_DE'] = de_store
        write_selection(selected, out_path, uns)
        print("[INFO] Wrote differentials h5ad: {}".format(out_path))
        return
    if detailed.empty and adata.raw is None:
        from .disk_differential import write_unfiltered
        _sanitize_de_store(de_store)
        write_unfiltered(adata, de_store, out_path)
        print("[INFO] Wrote differentials h5ad: {}".format(out_path))
        return
    if detailed.empty:
        print("[WARN] No DEGs; writing a copy of input with DE container only.")
        adx = adata.copy()
        _sanitize_de_store(de_store)
        if "cellHarmony_DE" in adx.uns:
            del adx.uns["cellHarmony_DE"]
        adx.uns["cellHarmony_DE"] = de_store
        if hasattr(adx, "var") and "_index" in adx.var.columns:
            adx.var = adx.var.drop(columns=["_index"])
        if adx.raw is not None and "_index" in adx.raw.var.columns:
            adx.raw.var = adx.raw.var.drop(columns=["_index"])
        adx.write(out_path)
        print("[INFO] Wrote differentials h5ad: {}".format(out_path))
        return

    deg_union = sorted(detailed["gene"].astype(str).unique().tolist())
    # restrict to union of DEGs (var filter); retain same obs
    # map deg gene names to var_names; skip if absent
    var_names = adata.var_names.astype(str)
    keep_mask = np.isin(var_names, np.array(deg_union, dtype=str))
    if keep_mask.sum() == 0:
        print("[WARN] None of the DEG genes match var_names; writing input with DE container only.")
        if adata.raw is None:
            from .disk_differential import write_unfiltered
            _sanitize_de_store(de_store)
            write_unfiltered(adata, de_store, out_path)
            print("[INFO] Wrote differentials h5ad: {}".format(out_path))
            return
        adx = adata.copy()
        _sanitize_de_store(de_store)
        if "cellHarmony_DE" in adx.uns:
            del adx.uns["cellHarmony_DE"]
        adx.uns["cellHarmony_DE"] = de_store
        if hasattr(adx, "var") and "_index" in adx.var.columns:
            adx.var = adx.var.drop(columns=["_index"])
        if adx.raw is not None and "_index" in adx.raw.var.columns:
            adx.raw.var = adx.raw.var.drop(columns=["_index"])
        adx.write(out_path)
        print("[INFO] Wrote differentials h5ad: {}".format(out_path))
        return

    adx = adata[:, keep_mask].copy()
    _sanitize_de_store(de_store)
    if adx.raw is not None:
        raw_var_names = adata.raw.var_names.astype(str)
        raw_keep_mask = np.isin(raw_var_names, np.array(deg_union, dtype=str))
        if raw_keep_mask.any():
            raw_subset = ad.AnnData(
                X=adata.raw[:, raw_keep_mask].X,
                obs=adata.obs.copy(),
                var=adata.raw.var.iloc[np.flatnonzero(raw_keep_mask)].copy(),
            )
            adx.raw = raw_subset
        else:
            adx.raw = None
    if "cellHarmony_DE" in adx.uns:
        del adx.uns["cellHarmony_DE"]
    adx.uns["cellHarmony_DE"] = de_store

    # Drop reserved column names before writing
    if hasattr(adx, "var") and "_index" in adx.var.columns:
        adx.var = adx.var.drop(columns=["_index"])
    if adx.raw is not None and "_index" in adx.raw.var.columns:
        adx.raw.var = adx.raw.var.drop(columns=["_index"])

    adx.write(out_path)
    print("[INFO] Wrote differentials h5ad: {}".format(out_path))


def _sanitize_de_store(de_store):
    assigned = de_store.get("assigned_groups")
    if isinstance(assigned, pd.DataFrame):
        for col in assigned.columns:
            assigned[col] = assigned[col].apply(lambda v: str(v) if not isinstance(v, str) else v)
        de_store["assigned_groups"] = assigned

    detailed = de_store.get("detailed_deg")
    if isinstance(detailed, pd.DataFrame):
        for col in detailed.columns:
            detailed[col] = detailed[col].apply(lambda v: str(v) if not isinstance(v, str) else v)
        de_store["detailed_deg"] = detailed

    # H5AD/AnnData uns writing treats dictionary keys and DataFrame column names as
    # HDF5 dataset/group paths. Labels containing "/" cause nested-path collisions
    # (e.g., "AT1" and "AT1/AT2"), so make all uns keys/columns HDF5-safe.
    def _sanitize_h5_label(label):
        return str(label).replace("/", "|")

    def _dedupe_labels(labels):
        seen = {}
        deduped = []
        for raw in labels:
            key = str(raw)
            count = seen.get(key, 0)
            if count == 0:
                deduped.append(key)
            else:
                deduped.append(f"{key}__{count + 1}")
            seen[key] = count + 1
        return deduped

    def _sanitize_dataframe_for_h5(df):
        out = df.copy()
        raw_cols = [str(col) for col in out.columns]
        safe_cols = _dedupe_labels([_sanitize_h5_label(col) for col in raw_cols])
        if safe_cols != raw_cols:
            out.columns = safe_cols
        return out

    def _sanitize_uns_obj(value):
        if isinstance(value, pd.DataFrame):
            return _sanitize_dataframe_for_h5(value)
        if isinstance(value, dict):
            out = {}
            for raw_key, raw_val in value.items():
                safe_key_base = _sanitize_h5_label(raw_key)
                safe_key = safe_key_base
                suffix = 2
                while safe_key in out:
                    safe_key = f"{safe_key_base}__{suffix}"
                    suffix += 1
                out[safe_key] = _sanitize_uns_obj(raw_val)
            return out
        if isinstance(value, list):
            return [_sanitize_uns_obj(v) for v in value]
        if isinstance(value, tuple):
            return tuple(_sanitize_uns_obj(v) for v in value)
        return value

    sanitized = _sanitize_uns_obj(de_store)
    if isinstance(sanitized, dict):
        # Keep column labels and lineage/order labels aligned after sanitization.
        for list_key in ("population_order", "lineage_order"):
            values = sanitized.get(list_key)
            if isinstance(values, list):
                sanitized[list_key] = _dedupe_labels([_sanitize_h5_label(v) for v in values])
        de_store.clear()
        de_store.update(sanitized)

def _unique_preserve_order(values):
    seen = set()
    ordered = []
    for val in values:
        if val in seen:
            continue
        seen.add(val)
        ordered.append(val)
    return ordered

def _write_cell_frequency_plots(
    adata,
    population_col,
    covariate_col,
    conditions,
    outdir,
    comparison_label,
    comparison_prefix=None,
    pop_order=None,
):
    if not conditions:
        print("[WARN] Skipping cell frequency plots: no conditions provided.")
        return {}

    condition_list = [str(c) for c in conditions]
    freq_obs = adata.obs.loc[
        adata.obs[covariate_col].isin(condition_list),
        [population_col, covariate_col],
    ].dropna()

    if freq_obs.empty:
        print("[WARN] Skipping cell frequency plots: no cells found for condition subset.")
        return {}

    freq_obs[population_col] = freq_obs[population_col].astype(str)
    freq_obs[covariate_col] = freq_obs[covariate_col].astype(str)

    unique_pops = list(freq_obs[population_col].unique())
    if pop_order:
        freq_order = [p for p in pop_order if p in unique_pops]
        freq_order.extend([p for p in unique_pops if p not in freq_order])
    else:
        freq_order = sorted(unique_pops)

    counts = (
        freq_obs.groupby([population_col, covariate_col])
        .size()
        .unstack(fill_value=0)
    )

    for cond in condition_list:
        if cond not in counts.columns:
            counts[cond] = 0

    counts = counts.reindex(freq_order).fillna(0)
    counts = counts.loc[counts.sum(axis=1) > 0]

    if counts.empty:
        print("[WARN] Skipping cell frequency plots: all populations have zero cells for condition subset.")
        return {}

    counts = counts.loc[:, [c for c in condition_list if c in counts.columns]]

    cluster_totals = counts.sum(axis=1).replace(0, np.nan)
    percent_by_cluster = counts.div(cluster_totals, axis=0).fillna(0) * 100.0

    group_totals = counts.sum(axis=0).replace(0, np.nan)
    percent_by_group = counts.div(group_totals, axis=1).fillna(0) * 100.0

    os.makedirs(outdir, exist_ok=True)
    prefix = comparison_prefix or comparison_label
    comp_component = NetPerspective.safe_component(prefix)
    pop_component = NetPerspective.safe_component(population_col)
    stacked_path = os.path.join(outdir, f"{comp_component}_stacked_{pop_component}.pdf")
    grouped_path = os.path.join(outdir, f"{comp_component}_by_condition_{pop_component}.pdf")
    stacked_png_path = os.path.join(outdir, f"{comp_component}_stacked_{pop_component}.png")
    grouped_png_path = os.path.join(outdir, f"{comp_component}_by_condition_{pop_component}.png")

    cmap = plt.get_cmap("tab20")
    colors = [cmap(i % cmap.N) for i in range(len(counts.columns))]

    fig1, ax1 = plt.subplots(figsize=(8, max(2.0, 0.4 * len(percent_by_cluster) + 2)))
    percent_by_cluster.plot(
        kind="barh",
        stacked=True,
        ax=ax1,
        color=colors,
        width=0.8,
        edgecolor="black",
        linewidth=0.2,
    )
    ax1.set_xlabel("Percent of cells per population")
    ax1.set_ylabel(population_col)
    ax1.set_title(f"Cell composition by {population_col}: {comparison_label}", fontsize=12)
    ax1.legend(
        title="Condition",
        bbox_to_anchor=(1.05, 1),
        loc="upper left",
        borderaxespad=0.0,
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    plt.tight_layout(rect=[0, 0, 0.85, 1])
    fig1.savefig(stacked_path, bbox_inches="tight")
    fig1.savefig(stacked_png_path, bbox_inches="tight", dpi=200)
    plt.close(fig1)
    print(f"[INFO] Wrote cell frequency stacked bar chart: {stacked_path}")

    fig2, ax2 = plt.subplots(figsize=(8, max(2.0, 0.4 * len(percent_by_group) + 2)))
    y_positions = np.arange(len(percent_by_group.index))
    n_cond = max(1, len(percent_by_group.columns))
    bar_height = 0.8 / n_cond
    offsets = (np.arange(n_cond) - (n_cond - 1) / 2.0) * bar_height

    for idx, cond in enumerate(percent_by_group.columns):
        ax2.barh(
            y_positions + offsets[idx],
            percent_by_group[cond],
            height=bar_height * 0.9,
            color=colors[idx],
            edgecolor="black",
            linewidth=0.2,
            label=cond,
        )

    ax2.set_yticks(y_positions)
    ax2.set_yticklabels(percent_by_group.index)
    ax2.invert_yaxis()
    ax2.set_xlabel("Percent of condition cells")
    ax2.set_ylabel(population_col)
    ax2.set_title(f"Cell frequency by condition: {comparison_label}", fontsize=12)
    ax2.legend(loc="best", frameon=False)
    plt.tight_layout()
    fig2.savefig(grouped_path, bbox_inches="tight")
    fig2.savefig(grouped_png_path, bbox_inches="tight", dpi=200)
    plt.close(fig2)
    print(f"[INFO] Wrote cell frequency comparison chart: {grouped_path}")

    freq_tsv_path = os.path.join(outdir, f"{comp_component}_cell_frequencies_{pop_component}.tsv")
    counts_long = counts.reset_index().melt(
        id_vars=population_col,
        var_name="condition",
        value_name="cell_count",
    )
    pct_group_long = percent_by_group.reset_index().melt(
        id_vars=population_col,
        var_name="condition",
        value_name="percent_of_condition",
    )
    pct_cluster_long = percent_by_cluster.reset_index().melt(
        id_vars=population_col,
        var_name="condition",
        value_name="percent_of_population",
    )
    freq_table = counts_long.merge(
        pct_group_long,
        on=[population_col, "condition"],
        how="left",
    ).merge(
        pct_cluster_long,
        on=[population_col, "condition"],
        how="left",
    )
    freq_table.sort_values(
        by=[population_col, "condition"],
        inplace=True,
    )
    freq_table.to_csv(freq_tsv_path, sep="\t", index=False, float_format="%.4f")
    print(f"[INFO] Wrote cell frequency table: {freq_tsv_path}")
    return {
        "stacked_pdf": stacked_path,
        "stacked_png": stacked_png_path,
        "grouped_pdf": grouped_path,
        "grouped_png": grouped_png_path,
        "tsv": freq_tsv_path,
    }

def _assign_integrated_groups(per_pop, population_order, alpha, fc_thresh, use_rawp, include_genes):
    if not include_genes:
        return pd.DataFrame(columns=["gene", "group", "key_p", "key_log2fc", "population_or_pattern"])

    log2_fc_thresh = np.log2(fc_thresh)
    rows = []

    for gene in sorted(include_genes):
        pattern = [0] * len(population_order)
        sig_entries = []
        for idx, pop_label in enumerate(population_order):
            df = per_pop.get(pop_label)
            if df is None or gene not in df.index:
                continue
            if "log2fc" not in df.columns:
                continue

            try:
                log2fc_val = float(df.at[gene, "log2fc"])
            except Exception:
                continue

            sig_col = "pval" if use_rawp and "pval" in df.columns else "fdr"
            if sig_col not in df.columns:
                continue
            try:
                pval_val = float(df.at[gene, sig_col])
            except Exception:
                continue

            if not np.isfinite(pval_val) or not np.isfinite(log2fc_val):
                continue

            if pval_val < alpha and abs(log2fc_val) > log2_fc_thresh:
                sign = 1 if log2fc_val > 0 else -1 if log2fc_val < 0 else 0
                if sign != 0:
                    sig_entries.append((pop_label, pval_val, log2fc_val))
                    pattern[idx] = sign

        if not sig_entries:
            continue

        key_pop, key_p, key_fc = min(sig_entries, key=lambda x: x[1])
        if len(sig_entries) == 1:
            rows.append([gene, "local", key_p, key_fc, key_pop])
            continue

        signs = [1 if entry[2] > 0 else -1 for entry in sig_entries]
        all_pos = all(s > 0 for s in signs)
        all_neg = all(s < 0 for s in signs)
        if all_pos or all_neg:
            rows.append([gene, "global", key_p, key_fc, "overall"])
        else:
            first_pop, first_p, first_fc = sig_entries[0]
            rows.append([gene, "local", first_p, first_fc, first_pop])

    return pd.DataFrame(rows, columns=["gene", "group", "key_p", "key_log2fc", "population_or_pattern"])

def _build_multi_comparison_de_store(comp_results, population_col, alpha, fc_thresh, use_rawp, base_pop_order=None):
    if not comp_results:
        return None

    if base_pop_order is None:
        base_pop_order = []
        for comp in comp_results:
            pop_order = comp["de_store"].get("population_order", [])
            if pop_order:
                base_pop_order = list(pop_order)
                break

    lineage_order = None
    for comp in comp_results:
        store = comp["de_store"]
        if "lineage_order" in store:
            lineage_order = store["lineage_order"]
            break

    if lineage_order:
        ordered = [p for p in lineage_order if p in base_pop_order]
        ordered.extend([p for p in base_pop_order if p not in ordered])
        base_pop_order = ordered

    per_pop = {}
    detailed_tables = []
    summary_tables = []
    fold_blocks = []

    for comp in comp_results:
        tag = comp["safe_tag"]
        store = comp["de_store"]
        per_pop_src = store.get("per_population_deg", {})
        for pop_name, df in per_pop_src.items():
            label = f"{pop_name}__{tag}"
            per_pop[label] = df.copy()

        det = store.get("detailed_deg")
        if det is not None and not det.empty:
            det2 = det.copy()
            det2["population"] = det2["population"].astype(str) + "__" + tag
            det2["comparison_tag"] = comp["tag"]
            detailed_tables.append(det2)

        summ = store.get("summary_per_population")
        if summ is not None and not summ.empty:
            summ2 = summ.copy()
            summ2["population"] = summ2["population"].astype(str) + "__" + tag
            summ2["comparison_tag"] = comp["tag"]
            summary_tables.append(summ2)

        fold = store.get("fold_matrix")
        if isinstance(fold, pd.DataFrame) and not fold.empty:
            fold2 = fold.copy()
            fold2.columns = [f"{str(col)}__{tag}" for col in fold2.columns]
            fold_blocks.append(fold2)

    if fold_blocks:
        fold_matrix = pd.concat(fold_blocks, axis=1, join="outer")
    else:
        fold_matrix = pd.DataFrame()

    if fold_matrix.empty and per_pop:
        fold_matrix = pd.DataFrame({k: v["log2fc"] for k, v in per_pop.items() if "log2fc" in v.columns})

    if not fold_matrix.empty:
        fold_matrix.index = fold_matrix.index.astype(str)

    comp_tags = [comp["safe_tag"] for comp in comp_results]
    population_order = []
    for pop in base_pop_order:
        for tag in comp_tags:
            col = f"{pop}__{tag}"
            if col in fold_matrix.columns:
                population_order.append(col)
    for col in fold_matrix.columns:
        if col not in population_order:
            population_order.append(col)

    if population_order:
        fold_matrix = fold_matrix.reindex(columns=population_order)

    if detailed_tables:
        detailed = pd.concat(detailed_tables, axis=0, ignore_index=True)
    else:
        detailed = pd.DataFrame(
            columns=[
                "gene",
                "population",
                "log2fc",
                "fdr",
                "pval",
                "case_label",
                "control_label",
                "n_case",
                "n_control",
                "case_mean_expr",
                "control_mean_expr",
            ]
        )

    if summary_tables:
        summary = pd.concat(summary_tables, axis=0, ignore_index=True)
    else:
        summary = pd.DataFrame(columns=["population", "n_case", "n_control", "num_DEG", "tested_genes"])

    include_genes = set()
    if not detailed.empty and "gene" in detailed.columns:
        include_genes = set(detailed["gene"].astype(str))
    else:
        for df in per_pop.values():
            include_genes.update(df.index.astype(str))

    assigned = _assign_integrated_groups(per_pop, population_order, alpha, fc_thresh, use_rawp, include_genes)

    de_store = {
        "summary_per_population": summary,
        "detailed_deg": detailed,
        "assigned_groups": assigned,
        "population_order": population_order,
        "fold_matrix": fold_matrix,
        "per_population_deg": per_pop,
        "alpha": float(alpha),
        "fc_thresh": float(fc_thresh),
        "use_rawp": bool(use_rawp),
        "case_label": "Multi-Comparison",
        "control_label": "",
        "comparison_label": "Multi-Comparison",
        "lineage_order": population_order,
    }
    return de_store


def _unique_labels(values):
    seen = {}
    resolved = []
    for raw in values:
        label = str(raw)
        count = seen.get(label, 0)
        if count == 0:
            resolved.append(label)
        else:
            resolved.append(f"{label}__{count + 1}")
        seen[label] = count + 1
    return resolved


def _build_perturb_celltype_de_store(
    comp_results,
    cell_type,
    perturb_target_col,
    alpha,
    fc_thresh,
    use_rawp,
):
    per_pop = {}
    detailed_tables = []
    summary_tables = []
    fold_blocks = []
    target_labels = []
    control_labels = []

    raw_labels = [str(comp["case_label"]) for comp in comp_results]
    resolved_labels = _unique_labels(raw_labels)

    # de_store keys/columns are HDF5-sanitized ("/" -> "|") but row values in
    # summary_per_population are not. Try the raw label first, fall back to the
    # sanitized form so labels like "AT1/AT2" still resolve.
    raw_cell = str(cell_type)
    sanitized_cell = raw_cell.replace("/", "|")
    candidate_keys = [raw_cell] if raw_cell == sanitized_cell else [raw_cell, sanitized_cell]

    def _lookup_pop_df(mapping):
        if not isinstance(mapping, dict):
            return None
        for key in candidate_keys:
            df = mapping.get(key)
            if df is not None:
                return df
        return None

    def _row_match(series):
        s = series.astype(str)
        mask = s == raw_cell
        if sanitized_cell != raw_cell:
            mask = mask | (s == sanitized_cell)
        return mask

    for comp, target_label in zip(comp_results, resolved_labels):
        store = comp["de_store"]
        per_population_deg = store.get("per_population_deg", {})
        source_df = _lookup_pop_df(per_population_deg)
        if source_df is None or source_df.empty:
            continue

        per_pop[target_label] = source_df.copy()
        target_labels.append(target_label)
        control_labels.append(str(comp["control_label"]))

        det = store.get("detailed_deg")
        if det is not None and not det.empty:
            det2 = det.loc[_row_match(det["population"])].copy()
            if not det2.empty:
                det2["population"] = target_label
                det2["comparison_tag"] = comp["tag"]
                det2["perturb_target"] = target_label
                detailed_tables.append(det2)

        summ = store.get("summary_per_population")
        if summ is not None and not summ.empty:
            summ2 = summ.loc[_row_match(summ["population"])].copy()
            if not summ2.empty:
                summ2["population"] = target_label
                summ2["comparison_tag"] = comp["tag"]
                summary_tables.append(summ2)

        fold = store.get("fold_matrix")
        if isinstance(fold, pd.DataFrame):
            fold_key = next((k for k in candidate_keys if k in fold.columns), None)
            if fold_key is not None:
                fold_blocks.append(fold.loc[:, [fold_key]].rename(columns={fold_key: target_label}))

    if not per_pop:
        return None

    if fold_blocks:
        fold_matrix = pd.concat(fold_blocks, axis=1, join="outer")
    else:
        fold_matrix = pd.DataFrame({label: df["log2fc"] for label, df in per_pop.items() if "log2fc" in df.columns})
    if not fold_matrix.empty:
        fold_matrix.index = fold_matrix.index.astype(str)
        fold_matrix = fold_matrix.reindex(columns=target_labels)

    if detailed_tables:
        detailed = pd.concat(detailed_tables, axis=0, ignore_index=True)
    else:
        detailed = pd.DataFrame(
            columns=[
                "gene",
                "population",
                "log2fc",
                "fdr",
                "pval",
                "case_label",
                "control_label",
                "n_case",
                "n_control",
                "case_mean_expr",
                "control_mean_expr",
            ]
        )

    if summary_tables:
        summary = pd.concat(summary_tables, axis=0, ignore_index=True)
    else:
        summary = pd.DataFrame(columns=["population", "n_case", "n_control", "num_DEG", "tested_genes"])

    include_genes = set()
    if not detailed.empty and "gene" in detailed.columns:
        include_genes = set(detailed["gene"].astype(str))
    else:
        for df in per_pop.values():
            include_genes.update(df.index.astype(str))

    assigned = _assign_integrated_groups(per_pop, target_labels, alpha, fc_thresh, use_rawp, include_genes)
    unique_controls = _unique_preserve_order(control_labels)

    return {
        "summary_per_population": summary,
        "detailed_deg": detailed,
        "assigned_groups": assigned,
        "population_order": target_labels,
        "fold_matrix": fold_matrix,
        "per_population_deg": per_pop,
        "alpha": float(alpha),
        "fc_thresh": float(fc_thresh),
        "use_rawp": bool(use_rawp),
        "case_label": "Perturbation",
        "control_label": unique_controls[0] if len(unique_controls) == 1 else ",".join(unique_controls),
        "comparison_label": f"{cell_type} perturbation screen",
        "lineage_order": target_labels,
        "perturb_screen": True,
        "perturb_target_col": str(perturb_target_col),
        "cell_type": str(cell_type),
    }


def build_perturb_screen_heatmaps(
    comp_results,
    outdir,
    perturb_target_col,
    alpha,
    fc_thresh,
    use_rawp,
    goelite_species=None,
    background_genes=None,
    obo_path=None,
    gaf_path=None,
    cache_dir=None,
    download_dir=None,
    min_term_size=5,
    max_term_size=2000,
):
    os.makedirs(outdir, exist_ok=True)

    cell_types = []
    for comp in comp_results:
        summary = comp["de_store"].get("summary_per_population")
        if summary is None or summary.empty:
            continue
        cell_types.extend(summary["population"].astype(str).tolist())
    cell_types = _unique_preserve_order(cell_types)

    outputs = []
    for cell_type in cell_types:
        cell_store = _build_perturb_celltype_de_store(
            comp_results=comp_results,
            cell_type=cell_type,
            perturb_target_col=perturb_target_col,
            alpha=alpha,
            fc_thresh=fc_thresh,
            use_rawp=use_rawp,
        )
        if cell_store is None:
            continue

        safe_cell = NetPerspective.safe_component(cell_type)
        heat_png = f"heatmap_{safe_cell}_by_{NetPerspective.safe_component(perturb_target_col)}.pdf"
        heat_tsv = f"heatmap_{safe_cell}_by_{NetPerspective.safe_component(perturb_target_col)}.tsv"

        goelite_payload = None
        if goelite_species:
            goelite_dir = os.path.join(outdir, "..", "GeneSetEnrichment", safe_cell)
            os.makedirs(goelite_dir, exist_ok=True)
            goelite_payload = run_goelite_for_clusters(
                de_store=cell_store,
                background_genes=background_genes,
                outdir=goelite_dir,
                comparison_tag=f"{safe_cell}_perturb",
                species=goelite_species,
                obo_path=obo_path,
                gaf_path=gaf_path,
                cache_dir=cache_dir,
                download_dir=download_dir,
                min_term_size=min_term_size,
                max_term_size=max_term_size,
            )

        build_fixed_order_heatmap(
            cell_store,
            outdir,
            perturb_target_col,
            float(fc_thresh),
            heatmap_png=heat_png,
            heatmap_tsv=heat_tsv,
            goelite_payload=goelite_payload,
            show_go_terms=bool(goelite_payload),
        )

        outputs.append({"cell_type": str(cell_type), "heatmap_pdf": os.path.join(outdir, heat_png), "heatmap_tsv": os.path.join(outdir, heat_tsv)})

    return outputs


def build_combined_perturb_heatmap(
    comp_results,
    outdir,
    perturb_target_col,
    alpha,
    fc_thresh,
    use_rawp,
    lineage_order=None,
    heatmap_basename=None,
    goelite_species=None,
    background_genes=None,
    obo_path=None,
    gaf_path=None,
    cache_dir=None,
    download_dir=None,
    min_term_size=5,
    max_term_size=2000,
):
    """Build a single heatmap aggregating all (target × cell-type) DE columns.

    Columns are ordered first by target (comp_results input order) then by
    cell type (lineage_order if provided, otherwise insertion order).
    Row grouping reuses _assign_integrated_groups on the combined per_pop dict.
    """
    if not comp_results:
        return None

    os.makedirs(outdir, exist_ok=True)

    raw_targets = [str(comp["case_label"]) for comp in comp_results]
    target_labels = _unique_labels(raw_targets)

    per_pop = {}
    fold_blocks = []
    detailed_tables = []
    summary_tables = []
    column_order = []
    cell_type_order_seen = []
    control_labels = []

    if lineage_order:
        lineage_clean = [str(p).replace("/", "|") for p in lineage_order]
    else:
        lineage_clean = []

    for comp, target_label in zip(comp_results, target_labels):
        store = comp["de_store"]
        control_labels.append(str(comp["control_label"]))

        per_population_deg = store.get("per_population_deg", {}) or {}
        cell_types_in_store = list(per_population_deg.keys())
        if lineage_clean:
            ordered = [p for p in lineage_clean if p in cell_types_in_store]
            ordered.extend([p for p in cell_types_in_store if p not in ordered])
        else:
            ordered = cell_types_in_store

        fold = store.get("fold_matrix")
        det = store.get("detailed_deg")
        summ = store.get("summary_per_population")

        for cell_type in ordered:
            source_df = per_population_deg.get(cell_type)
            if source_df is None or source_df.empty:
                continue

            combined_key = f"{target_label}__{cell_type}"
            per_pop[combined_key] = source_df.copy()
            column_order.append(combined_key)
            if cell_type not in cell_type_order_seen:
                cell_type_order_seen.append(cell_type)

            if isinstance(fold, pd.DataFrame) and cell_type in fold.columns:
                block = fold.loc[:, [cell_type]].rename(columns={cell_type: combined_key})
                fold_blocks.append(block)

            if det is not None and not det.empty:
                pop_series = det["population"].astype(str)
                mask = (pop_series == cell_type) | (pop_series == cell_type.replace("|", "/"))
                det2 = det.loc[mask].copy()
                if not det2.empty:
                    det2["population"] = combined_key
                    det2["comparison_tag"] = comp["tag"]
                    det2["perturb_target"] = target_label
                    detailed_tables.append(det2)

            if summ is not None and not summ.empty:
                pop_series = summ["population"].astype(str)
                mask = (pop_series == cell_type) | (pop_series == cell_type.replace("|", "/"))
                summ2 = summ.loc[mask].copy()
                if not summ2.empty:
                    summ2["population"] = combined_key
                    summ2["comparison_tag"] = comp["tag"]
                    summary_tables.append(summ2)

    if not per_pop:
        print("[WARN] Combined perturb heatmap: no per-population DE data found; skipping.")
        return None

    if fold_blocks:
        fold_matrix = pd.concat(fold_blocks, axis=1, join="outer")
    else:
        fold_matrix = pd.DataFrame(
            {key: df["log2fc"] for key, df in per_pop.items() if "log2fc" in df.columns}
        )
    if not fold_matrix.empty:
        fold_matrix.index = fold_matrix.index.astype(str)
        fold_matrix = fold_matrix.reindex(columns=column_order)

    if detailed_tables:
        detailed = pd.concat(detailed_tables, axis=0, ignore_index=True)
    else:
        detailed = pd.DataFrame(
            columns=[
                "gene", "population", "log2fc", "fdr", "pval",
                "case_label", "control_label", "n_case", "n_control",
                "case_mean_expr", "control_mean_expr",
            ]
        )

    if summary_tables:
        summary = pd.concat(summary_tables, axis=0, ignore_index=True)
    else:
        summary = pd.DataFrame(columns=["population", "n_case", "n_control", "num_DEG", "tested_genes"])

    include_genes = set()
    if not detailed.empty and "gene" in detailed.columns:
        include_genes = set(detailed["gene"].astype(str))
    if not include_genes:
        for df in per_pop.values():
            include_genes.update(df.index.astype(str))

    assigned = _assign_integrated_groups(per_pop, column_order, alpha, fc_thresh, use_rawp, include_genes)
    unique_controls = _unique_preserve_order(control_labels)

    combined_store = {
        "summary_per_population": summary,
        "detailed_deg": detailed,
        "assigned_groups": assigned,
        "population_order": column_order,
        "fold_matrix": fold_matrix,
        "per_population_deg": per_pop,
        "alpha": float(alpha),
        "fc_thresh": float(fc_thresh),
        "use_rawp": bool(use_rawp),
        "case_label": "Perturbation",
        "control_label": unique_controls[0] if len(unique_controls) == 1 else ",".join(unique_controls),
        "comparison_label": "All perturbations × cell types",
        "lineage_order": column_order,
        "perturb_screen": True,
        "perturb_target_col": str(perturb_target_col),
    }

    base = heatmap_basename or f"heatmap_combined_by_{NetPerspective.safe_component(perturb_target_col)}_and_celltype"
    heat_png = f"{base}.pdf"
    heat_tsv = f"{base}.tsv"

    goelite_payload = None
    if goelite_species:
        goelite_dir = os.path.join(outdir, "..", "GeneSetEnrichment", "combined")
        os.makedirs(goelite_dir, exist_ok=True)
        goelite_payload = run_goelite_for_clusters(
            de_store=combined_store,
            background_genes=background_genes,
            outdir=goelite_dir,
            comparison_tag="combined_perturb",
            species=goelite_species,
            obo_path=obo_path,
            gaf_path=gaf_path,
            cache_dir=cache_dir,
            download_dir=download_dir,
            min_term_size=min_term_size,
            max_term_size=max_term_size,
        )

    build_fixed_order_heatmap(
        combined_store,
        outdir,
        f"{perturb_target_col}__celltype",
        float(fc_thresh),
        heatmap_png=heat_png,
        heatmap_tsv=heat_tsv,
        goelite_payload=goelite_payload,
        show_go_terms=bool(goelite_payload),
    )

    return {
        "heatmap_pdf": os.path.join(outdir, heat_png),
        "heatmap_tsv": os.path.join(outdir, heat_tsv),
        "n_columns": len(column_order),
        "n_rows": len(assigned),
    }


def build_perturb_correlation_heatmap(
    comp_results,
    outdir,
    perturb_target_col,
    alpha,
    fc_thresh,
    use_rawp,
    lineage_order=None,
    heatmap_basename=None,
):
    """Pairwise Pearson correlation across (target × celltype) columns.

    Columns/rows of the heatmap are the same set of ``target__celltype``
    perturbation conditions used by the combined log2FC heatmap, restricted to
    the union of DEGs from each per-comparison assigned_groups table. Average
    linkage on (1 - r) correlation distance is used for clustering on both
    axes; row colors annotate target and cell type.
    """
    if not comp_results:
        return None

    os.makedirs(outdir, exist_ok=True)

    raw_targets = [str(comp["case_label"]) for comp in comp_results]
    target_labels = _unique_labels(raw_targets)

    fold_blocks = []
    column_meta = []
    deg_union = set()

    if lineage_order:
        lineage_clean = [str(p).replace("/", "|") for p in lineage_order]
    else:
        lineage_clean = []

    for comp, target_label in zip(comp_results, target_labels):
        store = comp["de_store"]
        per_population_deg = store.get("per_population_deg", {}) or {}
        fold = store.get("fold_matrix")
        assigned = store.get("assigned_groups")

        if assigned is not None and not assigned.empty and "gene" in assigned.columns:
            deg_union.update(assigned["gene"].astype(str).tolist())

        cell_types_in_store = list(per_population_deg.keys())
        if lineage_clean:
            ordered = [p for p in lineage_clean if p in cell_types_in_store]
            ordered.extend([p for p in cell_types_in_store if p not in ordered])
        else:
            ordered = cell_types_in_store

        for cell_type in ordered:
            source_df = per_population_deg.get(cell_type)
            if source_df is None or source_df.empty:
                continue
            if not isinstance(fold, pd.DataFrame) or cell_type not in fold.columns:
                continue

            combined_key = f"{target_label}__{cell_type}"
            block = fold.loc[:, [cell_type]].rename(columns={cell_type: combined_key})
            fold_blocks.append(block)
            column_meta.append(
                {
                    "column": combined_key,
                    "target": target_label,
                    "cell_type": cell_type,
                }
            )

    if not fold_blocks:
        print("[WARN] Perturb correlation heatmap: no fold-change blocks found; skipping.")
        return None
    if not deg_union:
        print("[WARN] Perturb correlation heatmap: no DEGs across comparisons; skipping.")
        return None

    fold_matrix = pd.concat(fold_blocks, axis=1, join="outer").astype(float)
    fold_matrix.index = fold_matrix.index.astype(str)
    available = sorted(deg_union & set(fold_matrix.index))
    if not available:
        print("[WARN] Perturb correlation heatmap: DEG union absent from fold matrix; skipping.")
        return None
    fold_matrix = fold_matrix.loc[available].fillna(0.0)

    if fold_matrix.shape[1] < 2:
        print(f"[WARN] Perturb correlation heatmap: only {fold_matrix.shape[1]} column(s); need >=2.")
        return None

    corr = fold_matrix.corr(method="pearson").fillna(0.0)

    try:
        from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
        from scipy.spatial.distance import squareform
    except ImportError as exc:
        print(f"[WARN] scipy.cluster unavailable ({exc}); skipping correlation heatmap.")
        return None

    dist = 1.0 - corr.values
    np.fill_diagonal(dist, 0.0)
    dist = np.clip(dist, 0.0, 2.0)
    dist = (dist + dist.T) / 2.0
    condensed = squareform(dist, checks=False)
    link = linkage(condensed, method="average")
    order = leaves_list(link)
    ordered_cols = [corr.columns[i] for i in order]

    corr_ordered = corr.loc[ordered_cols, ordered_cols]

    meta_df = pd.DataFrame(column_meta).set_index("column").loc[ordered_cols]
    targets_in_order = _unique_preserve_order(meta_df["target"].tolist())
    celltypes_in_order = _unique_preserve_order(meta_df["cell_type"].tolist())
    if lineage_clean:
        celltypes_in_order = [c for c in lineage_clean if c in celltypes_in_order] + [
            c for c in celltypes_in_order if c not in lineage_clean
        ]

    target_cmap = plt.get_cmap("tab20")
    cell_cmap = plt.get_cmap("Set3")
    target_colors = {t: target_cmap(i % target_cmap.N) for i, t in enumerate(targets_in_order)}
    cell_colors = {c: cell_cmap(i % cell_cmap.N) for i, c in enumerate(celltypes_in_order)}

    n = len(ordered_cols)
    side = max(6.0, 0.20 * n + 4.0)

    fig = plt.figure(figsize=(side + 3.5, side + 1.5))
    gs = fig.add_gridspec(
        2, 4,
        width_ratios=[1.2, 0.18, 0.18, side],
        height_ratios=[0.18 + 0.18, side],
        wspace=0.04,
        hspace=0.04,
    )

    ax_dendro_top = fig.add_subplot(gs[0, 3])
    dendrogram(link, ax=ax_dendro_top, no_labels=True, color_threshold=0)
    ax_dendro_top.set_xticks([])
    ax_dendro_top.set_yticks([])
    for spine in ax_dendro_top.spines.values():
        spine.set_visible(False)

    ax_dendro_left = fig.add_subplot(gs[1, 0])
    dendrogram(link, ax=ax_dendro_left, orientation="left", no_labels=True, color_threshold=0)
    ax_dendro_left.set_xticks([])
    ax_dendro_left.set_yticks([])
    for spine in ax_dendro_left.spines.values():
        spine.set_visible(False)

    ax_target = fig.add_subplot(gs[1, 1])
    ax_cell = fig.add_subplot(gs[1, 2])
    ax_heat = fig.add_subplot(gs[1, 3])

    target_strip = np.array([[*target_colors[t]] for t in meta_df["target"].tolist()]).reshape(-1, 1, 4)
    cell_strip = np.array([[*cell_colors[c]] for c in meta_df["cell_type"].tolist()]).reshape(-1, 1, 4)

    ax_target.imshow(target_strip, aspect="auto", interpolation="nearest", origin="upper")
    ax_target.set_xticks([])
    ax_target.set_yticks([])
    ax_target.set_xlabel("target", fontsize=11, rotation=90, labelpad=4)

    ax_cell.imshow(cell_strip, aspect="auto", interpolation="nearest", origin="upper")
    ax_cell.set_xticks([])
    ax_cell.set_yticks([])
    ax_cell.set_xlabel("cell type", fontsize=11, rotation=90, labelpad=4)

    vmax = float(np.nanmax(np.abs(corr_ordered.values))) if n > 0 else 1.0
    vmax = min(1.0, max(vmax, 0.2))
    im = ax_heat.imshow(
        corr_ordered.values,
        aspect="auto",
        cmap="RdBu_r",
        vmin=-vmax,
        vmax=vmax,
        interpolation="nearest",
        origin="upper",
    )

    tick_font = max(7, min(13, 320 / max(n, 1)))
    ax_heat.set_xticks(np.arange(n))
    ax_heat.set_xticklabels(ordered_cols, rotation=90, fontsize=tick_font)
    ax_heat.xaxis.tick_top()
    ax_heat.xaxis.set_label_position("top")
    ax_heat.set_yticks(np.arange(n))
    ax_heat.set_yticklabels(ordered_cols, fontsize=tick_font)
    ax_heat.yaxis.tick_right()
    ax_heat.yaxis.set_label_position("right")
    ax_heat.tick_params(axis="x", which="both", length=2, pad=4, bottom=False, labelbottom=False, top=True, labeltop=True)
    ax_heat.tick_params(axis="y", which="both", length=2, pad=4, left=False, labelleft=False, right=True, labelright=True)
    ax_heat.set_title(
        f"Pairwise Pearson correlation: log2FC across {fold_matrix.shape[0]} DEGs × {n} {perturb_target_col}×celltype conditions",
        fontsize=13,
        pad=18,
    )

    cax = fig.add_axes([0.30, 0.04, 0.40, 0.020])
    cbar = fig.colorbar(im, cax=cax, orientation="horizontal")
    cbar.set_label("Pearson r", fontsize=12)
    cbar.ax.tick_params(labelsize=10)

    legend_handles = []
    for t in targets_in_order:
        legend_handles.append(plt.Line2D([0], [0], marker="s", color="white", markerfacecolor=target_colors[t], markersize=12, label=f"{t}"))
    target_legend = ax_heat.legend(
        handles=legend_handles,
        title="target",
        bbox_to_anchor=(1.22, 1.0),
        loc="upper left",
        frameon=False,
        fontsize=11,
        title_fontsize=12,
    )
    ax_heat.add_artist(target_legend)

    cell_handles = [
        plt.Line2D([0], [0], marker="s", color="white", markerfacecolor=cell_colors[c], markersize=12, label=f"{c}")
        for c in celltypes_in_order
    ]
    ax_heat.legend(
        handles=cell_handles,
        title="cell type",
        bbox_to_anchor=(1.22, 0.55),
        loc="upper left",
        frameon=False,
        fontsize=11,
        title_fontsize=12,
    )

    base = heatmap_basename or f"perturb_correlation_by_{NetPerspective.safe_component(perturb_target_col)}_and_celltype"
    out_pdf = os.path.join(outdir, f"{base}.pdf")
    out_png = os.path.join(outdir, f"{base}.png")
    out_svg = os.path.join(outdir, f"{base}.svg")
    out_tsv = os.path.join(outdir, f"{base}.tsv")
    meta_tsv = os.path.join(outdir, f"{base}_annotations.tsv")

    plt.savefig(out_pdf, bbox_inches="tight")
    plt.savefig(out_png, bbox_inches="tight", dpi=200)
    plt.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)
    corr_ordered.to_csv(out_tsv, sep="\t", float_format="%.5f")
    meta_df.reset_index().to_csv(meta_tsv, sep="\t", index=False)

    print(
        f"[INFO] Wrote perturb correlation heatmap "
        f"({fold_matrix.shape[0]} DEGs × {n} conditions): {out_pdf}"
    )
    return {
        "heatmap_pdf": out_pdf,
        "heatmap_tsv": out_tsv,
        "annotations_tsv": meta_tsv,
        "n_conditions": n,
        "n_genes": int(fold_matrix.shape[0]),
    }


def _write_perturb_target_frequency_plots(
    source_adata,
    population_col,
    perturb_target_col,
    targets,
    outdir,
    pop_order=None,
    comparison_label="Perturb screen",
    comparison_prefix="Perturb-Comparison",
):
    """Per cell state, show what % of cells come from each perturbation target.

    Each cell state's bars sum to 100%. Restricted to ``targets`` (the union
    of numerator + denominator perturbations across all comparisons).
    """
    if source_adata is None:
        print("[WARN] Skipping perturb-target frequency plots: no source adata.")
        return {}
    if not targets:
        print("[WARN] Skipping perturb-target frequency plots: no targets provided.")
        return {}
    if perturb_target_col not in source_adata.obs.columns:
        print(f"[WARN] '{perturb_target_col}' not in obs; skipping perturb-target frequency plots.")
        return {}
    if population_col not in source_adata.obs.columns:
        print(f"[WARN] '{population_col}' not in obs; skipping perturb-target frequency plots.")
        return {}

    target_list = [str(t) for t in targets]
    obs = source_adata.obs.loc[
        source_adata.obs[perturb_target_col].astype(str).isin(target_list),
        [population_col, perturb_target_col],
    ].dropna()

    if obs.empty:
        print("[WARN] No cells match the requested targets for frequency plot.")
        return {}

    obs[population_col] = obs[population_col].astype(str)
    obs[perturb_target_col] = obs[perturb_target_col].astype(str)

    unique_pops = list(obs[population_col].unique())
    if pop_order:
        freq_order = [p for p in pop_order if p in unique_pops]
        freq_order.extend([p for p in unique_pops if p not in freq_order])
    else:
        freq_order = sorted(unique_pops)

    counts = (
        obs.groupby([population_col, perturb_target_col])
        .size()
        .unstack(fill_value=0)
    )
    for t in target_list:
        if t not in counts.columns:
            counts[t] = 0
    counts = counts.reindex(freq_order).fillna(0)
    counts = counts.loc[counts.sum(axis=1) > 0]
    if counts.empty:
        print("[WARN] All populations have zero cells for the requested targets.")
        return {}
    counts = counts.loc[:, [t for t in target_list if t in counts.columns]]

    row_totals = counts.sum(axis=1).replace(0, np.nan)
    pct_by_pop = counts.div(row_totals, axis=0).fillna(0) * 100.0

    os.makedirs(outdir, exist_ok=True)
    comp_component = NetPerspective.safe_component(comparison_prefix)
    pop_component = NetPerspective.safe_component(population_col)
    target_component = NetPerspective.safe_component(perturb_target_col)

    stacked_pdf = os.path.join(outdir, f"{comp_component}_target_stacked_{pop_component}.pdf")
    stacked_png = os.path.join(outdir, f"{comp_component}_target_stacked_{pop_component}.png")
    freq_tsv = os.path.join(outdir, f"{comp_component}_target_frequencies_{pop_component}.tsv")

    cmap = plt.get_cmap("tab20")
    colors = [cmap(i % cmap.N) for i in range(len(pct_by_pop.columns))]

    fig, ax = plt.subplots(figsize=(8, max(2.0, 0.4 * len(pct_by_pop) + 2)))
    pct_by_pop.plot(
        kind="barh",
        stacked=True,
        ax=ax,
        color=colors,
        width=0.8,
        edgecolor="black",
        linewidth=0.2,
    )
    ax.set_xlabel(f"Percent of cells per {population_col}")
    ax.set_ylabel(population_col)
    ax.set_title(f"{perturb_target_col} composition per {population_col}: {comparison_label}", fontsize=12)

    row_total_counts = counts.sum(axis=1).reindex(pct_by_pop.index)
    label_x = 100.0 + max(1.5, ax.get_xlim()[1] * 0.015)
    for y_idx, pop_name in enumerate(pct_by_pop.index):
        total = int(row_total_counts.get(pop_name, 0))
        ax.text(
            label_x,
            y_idx,
            f"n={total}",
            va="center",
            ha="left",
            fontsize=8,
            color="black",
            clip_on=False,
        )
    ax.set_xlim(0, label_x + max(8.0, label_x * 0.12))

    ax.legend(
        title=perturb_target_col,
        bbox_to_anchor=(1.18, 1),
        loc="upper left",
        borderaxespad=0.0,
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )
    plt.tight_layout(rect=[0, 0, 0.80, 1])
    fig.savefig(stacked_pdf, bbox_inches="tight")
    fig.savefig(stacked_png, bbox_inches="tight", dpi=200)
    plt.close(fig)
    print(f"[INFO] Wrote perturb-target frequency chart: {stacked_pdf}")

    counts_long = counts.reset_index().melt(
        id_vars=population_col, var_name=perturb_target_col, value_name="cell_count"
    )
    pct_long = pct_by_pop.reset_index().melt(
        id_vars=population_col, var_name=perturb_target_col, value_name="percent_of_population"
    )
    freq_table = counts_long.merge(pct_long, on=[population_col, perturb_target_col], how="left")
    freq_table.sort_values(by=[population_col, perturb_target_col], inplace=True)
    freq_table.to_csv(freq_tsv, sep="\t", index=False, float_format="%.4f")
    print(f"[INFO] Wrote perturb-target frequency table: {freq_tsv}")

    return {
        "stacked_pdf": stacked_pdf,
        "freq_tsv": freq_tsv,
        "n_targets": len(counts.columns),
        "n_populations": len(counts.index),
    }

# --------------------------------- CLI ------------------------------------ #

def parse_comparisons_arg(comp_str):
    """
    Parse comparisons string like:
      "breast-cancer|wild-type;A|B"
    into list of tuples: [(case, control), ...]
    """
    comps = []
    if comp_str is None or len(comp_str.strip()) == 0:
        return comps
    parts = [p for p in comp_str.split(";") if len(p.strip()) > 0]
    for p in parts:
        bits = [b for b in p.split("|") if len(b.strip()) > 0]
        if len(bits) != 2:
            print("[ERROR] Invalid comparison '{}'; expected 'CASE|CONTROL'.".format(p), file=sys.stderr)
            sys.exit(1)
        comps.append((bits[0], bits[1]))
    return comps


def load_cell_state_override(path):
    """Read the disease-to-normal pairings, or return None when no file is given.

    Nathan's design: the pairing is literature based, so this function reads it and never
    guesses one. It requires disease_state and reference_state, keeps every other column so a
    source citation travels with the pairing, and drops exact duplicates.
    """
    if not path:
        return None
    import csv as _csv
    import os as _os
    if not _os.path.exists(path):
        raise SystemExit("--cell_state_override: no such file: {}".format(path))
    with open(path, "r") as handle:
        head = handle.readline()
        delim = "\t" if head.count("\t") >= head.count(",") else ","
        handle.seek(0)
        rows = [dict(r) for r in _csv.DictReader(handle, delimiter=delim)]
    if not rows:
        raise SystemExit("--cell_state_override: {} holds no data rows".format(path))
    have = set(rows[0].keys())
    need = {"disease_state", "reference_state"}
    if not need.issubset(have):
        raise SystemExit(
            "--cell_state_override: {} needs columns {} but holds {}".format(
                path, sorted(need), sorted(have)))
    seen, keep = set(), []
    for r in rows:
        key = (str(r["disease_state"]).strip(), str(r["reference_state"]).strip())
        if key in seen:
            continue
        seen.add(key)
        keep.append(r)
    print("[INFO] --cell_state_override: {} pairings read from {}".format(len(keep), path))
    for r in keep:
        extra = {k: v for k, v in r.items()
                 if k not in ("disease_state", "reference_state") and v}
        print("[INFO]   {} -> {}{}".format(
            r["disease_state"], r["reference_state"],
            "  ({})".format("; ".join("{}={}".format(k, v) for k, v in extra.items()))
            if extra else ""))
    return keep


# -------------------- Splicing heatmap from long-read dPSI differentials ------------------- #
def _splicing_event_label(symbol, feature):
    """Display label for one splicing event: '<symbol> <junction pair>' with the gene ID prefixes removed."""
    sides = [s.split(":", 1)[1] if ":" in s else s for s in str(feature).split("|")]
    sym = symbol if isinstance(symbol, str) and symbol and symbol != "nan" else str(feature).split(":", 1)[0]
    return f"{sym} {'|'.join(sides)}"


def _splicing_state_tables(splicing_dir, case_label, control_label, pattern="*_stats-annotated.txt"):
    """(state, path) for <case>-<control>-<state> or <control>-<case>-<state> stats files."""
    out = []
    for path in sorted(glob.glob(os.path.join(splicing_dir, pattern))):
        stem = os.path.basename(path)[:-len("_stats-annotated.txt")]
        for x, y in ((case_label, control_label), (control_label, case_label)):
            if stem.startswith(f"{x}-{y}-"):
                out.append((stem[len(f"{x}-{y}-"):], path))
                break
    if not out:
        raise FileNotFoundError(f"no {case_label}-{control_label}-<state>_stats-annotated.txt files in {splicing_dir}")
    return out


def _pooled_psi_test(psi, grp, columns, case_label, control_label, labels):
    """limmaCompute (the test that wrote the per-state dPSI tables) on the pooled pseudobulk columns; returns
    log2fc (= dPSI case - control), pval, fdr indexed by event label."""
    from ..oncosplice import metadataAnalysis as ma
    sub = psi[columns]
    g = pd.DataFrame({"grp": [grp[c] for c in columns]}, index=columns)
    res = ma.limmaCompute(sub, g, grpvar="grp", min_group_size=2)
    diff = res[f"Mean_{case_label}"].astype(float) - res[f"Mean_{control_label}"].astype(float)
    out = pd.DataFrame({"log2fc": diff.to_numpy(), "pval": res["mwuPval"].astype(float).to_numpy(),
                        "fdr": res["mwuAdjPval"].astype(float).to_numpy()}, index=[labels[f] for f in res.index])
    return out


def build_splicing_de_store(splicing_dir, case_label, control_label, psi_h5ad, groups_file, alpha=0.05, dpsi=0.1,
                            use_rawp=True, min_n=3, lineage_order=None, value_limit=0.5, log=print):
    """A cellHarmony de_store from long-read dPSI covariate tables, so build_fixed_order_heatmap draws them.

    Per state (population): every event with >= min_n donors per group; dPSI = Mean_case - Mean_control is stored as
    'log2fc' and the hit rule is P < alpha (raw P with use_rawp, else BH FDR) and |dPSI| > dpsi, i.e. fc_thresh =
    2**dpsi in the cellHarmony rule |log2fc| > log2(fc_thresh). The pooled tests that decide global and co-regulated
    events run limmaCompute (the test behind the per-state tables) on the PSI pseudobulks of all states, or of the
    states in each top co-regulation pattern; groups come from groups_file (uid, groups). Grouping is
    _top_coreg_patterns and _assign_de_groups, shared with run_de_for_comparisons."""
    import anndata as ad
    from ..long_read.comparisons import _resolve_uid
    from ..long_read import isoform_automate as isoa
    fc_thresh = float(2 ** dpsi)
    per_pop, detailed_parts, summary, labels = {}, [], [], {}
    for state, path in _splicing_state_tables(splicing_dir, case_label, control_label):
        d = pd.read_csv(path, sep="\t", dtype={"Feature": str, "Gene_Symbol": str}, low_memory=False)
        if not d.Feature.is_unique:
            raise ValueError(f"{path}: duplicate Feature rows")
        mc = pd.to_numeric(d[f"Mean_{case_label}"], errors="coerce")
        mk = pd.to_numeric(d[f"Mean_{control_label}"], errors="coerce")
        fcol = [c for c in d.columns if c.startswith("DiffMeans_")][0]
        diff = mc - mk
        stored = pd.to_numeric(d[fcol], errors="coerce")
        sign = 1.0 if fcol == f"DiffMeans_{case_label}_m_{control_label}" else -1.0
        ok = diff.notna() & stored.notna()
        if not np.allclose(diff[ok], sign * stored[ok], atol=1e-5):
            raise ValueError(f"{path}: {fcol} does not equal the difference of its Mean columns")
        nc = pd.to_numeric(d[f"N_{case_label}"], errors="coerce")
        nk = pd.to_numeric(d[f"N_{control_label}"], errors="coerce")
        pv = pd.to_numeric(d["ebayesPval"], errors="coerce")
        fd = pd.to_numeric(d["ebayesAdjPval"], errors="coerce")
        keep = (nc >= min_n) & (nk >= min_n) & pv.notna() & diff.notna()
        d = d[keep]
        lab = [_splicing_event_label(s, f) for s, f in zip(d.Gene_Symbol, d.Feature)]
        for f, l in zip(d.Feature, lab):
            if labels.setdefault(f, l) != l:
                raise ValueError(f"event {f} has two labels ({labels[f]}, {l})")
        df = pd.DataFrame({"gene": lab, "feature": d.Feature.to_numpy(), "log2fc": diff[keep].to_numpy(),
                           "pval": pv[keep].to_numpy(), "fdr": fd[keep].to_numpy(),
                           "n_case": nc[keep].to_numpy(), "n_control": nk[keep].to_numpy(),
                           "case_mean_expr": mc[keep].to_numpy(), "control_mean_expr": mk[keep].to_numpy()})
        if not df.gene.is_unique:
            raise ValueError(f"{path}: event labels are not unique")
        per_pop[state] = df.set_index("gene")
        base = df.pval if use_rawp else df.fdr
        sig = (base < alpha) & (df.log2fc.abs() > dpsi)
        det = df[sig].copy()
        det["population"] = state; det["case_label"] = case_label; det["control_label"] = control_label
        detailed_parts.append(det)
        summary.append(dict(population=state, tested_events=int(len(df)), significant_events=int(sig.sum())))
        log(f"[splicing-heatmap] {state}: {int(sig.sum()):,} of {len(df):,} events")
    states = list(per_pop)
    if lineage_order:
        pop_order = [s for s in lineage_order if s in per_pop] + [s for s in states if s not in lineage_order]
    else:
        pop_order = states
    detailed = pd.concat(detailed_parts, ignore_index=True)
    detailed["sig_metric"] = detailed.pval if use_rawp else detailed.fdr
    fold_matrix = pd.DataFrame({s: per_pop[s].log2fc for s in pop_order})

    # the column -> group map of the run that wrote the dPSI tables (comparisons.compute_differentials): uid, library
    # and gff name of every sample, from the same metadata file
    uid_to_group = isoa.get_sample_to_group(isoa.import_metadata(groups_file), "junction")
    a = ad.read_h5ad(psi_h5ad)
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    psi = pd.DataFrame(X.T, index=list(a.var_names), columns=list(a.obs_names))
    psi = psi.loc[psi.index.isin(set(labels))]
    col_state = {c: c.split(".", 1)[0] for c in psi.columns}
    grp = {c: uid_to_group.get(_resolve_uid(c.split(".", 1)[1], uid_to_group, "junction")) for c in psi.columns}
    cc = [c for c in psi.columns if grp[c] in (case_label, control_label) and col_state[c] in per_pop]
    n_case = sum(grp[c] == case_label for c in cc); n_ctrl = sum(grp[c] == control_label for c in cc)
    log(f"[splicing-heatmap] pooled tests on {len(psi):,} events x {n_case} {case_label} + {n_ctrl} {control_label} "
        f"pseudobulks")
    if min(n_case, n_ctrl) < 2:
        raise ValueError(f"pooled test needs >= 2 {case_label} and {control_label} pseudobulks; got {n_case} and {n_ctrl} "
                         f"(check that {groups_file} names the PSI columns)")
    pooled_overall = _pooled_psi_test(psi, grp, cc, case_label, control_label, labels)
    top_patterns = _top_coreg_patterns(per_pop, pop_order, alpha, use_rawp)
    coreg_tables = []
    for pat in top_patterns:
        pops_sel = [pop_order[i] for i, v in enumerate(pat) if v != 0]
        cols = [c for c in cc if col_state[c] in pops_sel]
        if min(sum(grp[c] == case_label for c in cols), sum(grp[c] == control_label for c in cols)) < 2:
            continue
        dfc = _pooled_psi_test(psi, grp, cols, case_label, control_label, labels).reset_index(names="gene")
        dfc["pattern"] = _pattern_to_label(pat, pop_order)
        coreg_tables.append(dfc)
    coreg_df = (pd.concat(coreg_tables, ignore_index=True) if coreg_tables
                else pd.DataFrame(columns=["gene", "log2fc", "fdr", "pval", "pattern"]))
    assigned = _assign_de_groups(detailed, per_pop, pop_order, pooled_overall, coreg_df, alpha, fc_thresh, use_rawp)
    return {"summary_per_population": pd.DataFrame(summary), "detailed_deg": detailed, "pooled_overall": pooled_overall,
            "coreg_pooled": coreg_df, "assigned_groups": assigned, "population_order": pop_order,
            "case_label": str(case_label), "control_label": str(control_label),
            "method": "limmaCompute on long-read PSI pseudobulks", "alpha": float(alpha), "fc_thresh": fc_thresh,
            "per_population_deg": per_pop, "fold_matrix": fold_matrix, "lineage_order": pop_order,
            "use_rawp": bool(use_rawp), "comparison_label": f"{case_label} vs {control_label}",
            "title_prefix": "Long-read splicing dPSI", "value_label": f"dPSI ({case_label} - {control_label})",
            "value_limit": float(value_limit), "event_features": labels, "group_coreg_by_pattern": True}


def main_splicing_heatmap(argv):
    """splicing-heatmap: the ordered cellHarmony differential heatmap from a folder of long-read dPSI covariate tables."""
    ap = argparse.ArgumentParser(
        prog="cellHarmony_differential splicing-heatmap",
        description="Draw the cellHarmony fixed-order differential heatmap (global, co-regulated, then local events "
                    "per population) from long-read splicing differentials (<case>-<control>-<state>_stats-annotated.txt, "
                    "e.g. dPSI-covariate-events).")
    ap.add_argument("--splicing_dir", required=True, help="folder of <case>-<control>-<state>_stats-annotated.txt tables")
    ap.add_argument("--case", required=True, help="case group label (e.g. aged)")
    ap.add_argument("--control", required=True, help="control group label (e.g. young)")
    ap.add_argument("--groups", required=True, help="metadata with uid and groups columns (pseudobulk -> group)")
    ap.add_argument("--psi_h5ad", default=None,
                    help="PSI pseudobulk matrix for the pooled tests (default: psi_combined_pseudo_cluster.h5ad beside "
                         "--splicing_dir)")
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--use_rawp", action="store_true", help="hit rule on raw P instead of BH FDR")
    ap.add_argument("--dpsi", type=float, default=0.1, help="hit rule |dPSI| > this")
    ap.add_argument("--min_n", type=int, default=3, help="donors with a value in each group")
    ap.add_argument("--lineage_order", default=None, help="one population per line; column order")
    ap.add_argument("--population_label", default="cell state", help="label of the population axis")
    ap.add_argument("--value_limit", type=float, default=0.5, help="colour scale limit, +/- dPSI")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    psi_h5ad = a.psi_h5ad or os.path.join(os.path.dirname(os.path.normpath(a.splicing_dir)), "psi_combined_pseudo_cluster.h5ad")
    order = [s.strip() for s in open(a.lineage_order) if s.strip()] if a.lineage_order else None
    store = build_splicing_de_store(a.splicing_dir, a.case, a.control, psi_h5ad, a.groups, alpha=a.alpha, dpsi=a.dpsi,
                                    use_rawp=a.use_rawp, min_n=a.min_n, lineage_order=order, value_limit=a.value_limit)
    tag = f"{a.case}_vs_{a.control}_splicing"
    heat_dir = os.path.join(a.outdir, "heatmaps"); deg_dir = os.path.join(a.outdir, "DEGs")
    os.makedirs(heat_dir, exist_ok=True); os.makedirs(deg_dir, exist_ok=True)
    label = NetPerspective.safe_component(a.population_label)
    build_fixed_order_heatmap(store, heat_dir, a.population_label, store["fc_thresh"],
                              heatmap_png=f"heatmap_{tag}_by_{label}.pdf", heatmap_tsv=f"heatmap_{tag}_by_{label}.tsv")
    store["detailed_deg"].to_csv(os.path.join(deg_dir, f"DEG_detailed_{tag}.tsv"), sep="\t", index=False)
    store["assigned_groups"].to_csv(os.path.join(deg_dir, f"DEG_assigned_groups_{tag}.tsv"), sep="\t", index=False)
    store["summary_per_population"].to_csv(os.path.join(deg_dir, f"DEG_summary_{tag}.tsv"), sep="\t", index=False)
    store["pooled_overall"].reset_index(names="gene").to_csv(os.path.join(deg_dir, f"DEG_pooled_overall_{tag}.tsv"),
                                                              sep="\t", index=False)
    store["coreg_pooled"].to_csv(os.path.join(deg_dir, f"DEG_coreg_pooled_{tag}.tsv"), sep="\t", index=False)
    pd.Series(store["event_features"]).rename_axis("feature").rename("label").to_csv(
        os.path.join(deg_dir, f"event_labels_{tag}.tsv"), sep="\t")
    g = store["assigned_groups"].group.value_counts().to_dict()
    with open(os.path.join(a.outdir, f"parameters_{tag}.json"), "w") as fh:
        json.dump(dict(tool="altanalyze3.components.cellHarmony.cellHarmony_differential splicing-heatmap",
                       argv=sys.argv, args=vars(a), psi_h5ad=psi_h5ad, assigned_groups=g,
                       populations=store["population_order"],
                       events_significant=int(len(store["detailed_deg"]))), fh, indent=2)
    print(f"[splicing-heatmap] assigned groups: {g}")
    return store


def load_splicing_store_from_run(run_dir, features=None):
    """Rebuild the heatmap store of a finished splicing-heatmap run from its saved tables (DEGs/*.tsv, the heatmap TSV,
    parameters JSON), optionally keeping only events of the named genes (first token of the event label) or exact
    labels. Group assignment, ranking and populations are the run's own; nothing is retested."""
    import glob as _glob
    par = json.load(open(_glob.glob(os.path.join(run_dir, "parameters_*_splicing.json"))[0]))
    case, control = par["args"]["case"], par["args"]["control"]
    tag = f"{case}_vs_{control}_splicing"
    deg = os.path.join(run_dir, "DEGs")
    assigned = pd.read_csv(os.path.join(deg, f"DEG_assigned_groups_{tag}.tsv"), sep="\t")
    detailed = pd.read_csv(os.path.join(deg, f"DEG_detailed_{tag}.tsv"), sep="\t")
    heat = pd.read_csv(_glob.glob(os.path.join(run_dir, "heatmaps", f"heatmap_{tag}_by_*.tsv"))[0], sep="\t", index_col=0)
    heat.index = [str(i).split(":", 1)[1] if ":" in str(i) else str(i) for i in heat.index]
    heat.columns = [str(c).split(":", 1)[0] for c in heat.columns]
    if features:
        want = set(features)
        keep = lambda labels: [l for l in labels if l in want or str(l).split(" ", 1)[0] in want]
        k = set(keep(assigned.gene))
        missing = sorted(want - {str(l).split(" ", 1)[0] for l in k} - k)
        if missing:
            print(f"[splicing-heatmap-subset] no assigned aging event for: {', '.join(missing)}")
        assigned = assigned[assigned.gene.isin(k)]
        detailed = detailed[detailed.gene.isin(k)]
        heat = heat.loc[[i for i in heat.index if i in k]]
    pops = list(heat.columns)
    return {"detailed_deg": detailed, "assigned_groups": assigned, "fold_matrix": heat, "population_order": pops,
            "lineage_order": pops, "case_label": case, "control_label": control, "alpha": float(par["args"]["alpha"]),
            "use_rawp": bool(par["args"]["use_rawp"]), "comparison_label": f"{case} vs {control}",
            "title_prefix": "Long-read splicing dPSI", "value_label": f"dPSI ({case} - {control})",
            "value_limit": float(par["args"]["value_limit"]), "group_coreg_by_pattern": True,
            "pooled_overall": pd.DataFrame(), "coreg_pooled": pd.DataFrame(),
            "fc_thresh": float(2 ** float(par["args"]["dpsi"])), "population_label": par["args"]["population_label"]}


def main_splicing_heatmap_subset(argv):
    """splicing-heatmap-subset: the same fixed-order heatmap for a named set of genes, from a finished run."""
    ap = argparse.ArgumentParser(prog="cellHarmony_differential splicing-heatmap-subset",
                                 description="Redraw a finished splicing-heatmap run for a named set of genes or event "
                                             "labels with build_fixed_order_heatmap (the run's own grouping and order).")
    ap.add_argument("--run_dir", required=True, help="outdir of a splicing-heatmap run")
    ap.add_argument("--features", required=True,
                    help="comma-separated gene symbols or event labels, or a file with one per line")
    ap.add_argument("--name", required=True, help="tag for the output file names")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    feats = ([l.strip() for l in open(a.features) if l.strip()] if os.path.exists(a.features)
             else [f.strip() for f in a.features.split(",") if f.strip()])
    store = load_splicing_store_from_run(a.run_dir, feats)
    os.makedirs(a.outdir, exist_ok=True)
    label = NetPerspective.safe_component(store["population_label"])
    base = f"heatmap_{store['case_label']}_vs_{store['control_label']}_splicing_{NetPerspective.safe_component(a.name)}_by_{label}"
    build_fixed_order_heatmap(store, a.outdir, store["population_label"], store["fc_thresh"],
                              heatmap_png=base + ".pdf", heatmap_tsv=base + ".tsv")
    print(f"[splicing-heatmap-subset] {a.name}: {len(store['assigned_groups'])} events of {len(feats)} requested features; "
          f"groups {store['assigned_groups'].group.value_counts().to_dict()}")
    return store


def _read_heatmap_tsv(path):
    """Heatmap TSV -> (row block labels, genes, populations, values) as build_fixed_order_heatmap wrote it."""
    heat = pd.read_csv(path, sep="\t", index_col=0, float_precision="round_trip")
    blocks = [str(i).rsplit(":", 1)[0] if ":" in str(i) else "" for i in heat.index]
    genes = [str(i).rsplit(":", 1)[1] if ":" in str(i) else str(i) for i in heat.index]
    pops = [str(c).split(":", 1)[0] for c in heat.columns]
    return blocks, genes, pops, heat.to_numpy(dtype=float)


def load_gene_store_from_run(comparison_dir, alpha=0.05, use_rawp=False):
    """Rebuild the heatmap store of one finished gene comparison (<outdir>/<case>_vs_<control>/) from its saved tables:
    DEGs/DEG_assigned_groups, DEG_detailed, DEG_fold_matrix, DEG_summary, DEG_pooled_overall and DEG_coreg_pooled
    when present, and the heatmap TSV for the population (column) order. Group assignment and ranking are the run's
    own; nothing is retested. alpha and use_rawp must be the values the run used. Tables are parsed with
    float_precision="round_trip": the default parser is off by one ulp on some values."""
    import glob as _glob
    deg = os.path.join(comparison_dir, "DEGs")
    found = _glob.glob(os.path.join(deg, "DEG_assigned_groups_*.tsv"))
    if len(found) != 1:
        raise FileNotFoundError(f"{comparison_dir}: expected one DEG_assigned_groups_*.tsv, found {len(found)}")
    tag = os.path.basename(found[0])[len("DEG_assigned_groups_"):-len(".tsv")]
    heats = _glob.glob(os.path.join(comparison_dir, "heatmaps", f"heatmap_{tag}_by_*.tsv"))
    if len(heats) != 1:
        raise FileNotFoundError(f"{comparison_dir}: expected one heatmaps/heatmap_{tag}_by_*.tsv, found {len(heats)}")
    population_col = os.path.basename(heats[0])[len(f"heatmap_{tag}_by_"):-len(".tsv")]
    assigned = pd.read_csv(found[0], sep="\t", float_precision="round_trip")
    detailed = pd.read_csv(os.path.join(deg, f"DEG_detailed_{tag}.tsv"), sep="\t", float_precision="round_trip")
    for frame in (assigned, detailed):
        frame["gene"] = frame["gene"].astype(str)
    detailed["population"] = detailed["population"].astype(str)
    assigned["population_or_pattern"] = assigned["population_or_pattern"].astype(str)
    fold = pd.read_csv(os.path.join(deg, f"DEG_fold_matrix_{tag}.tsv"), sep="\t", index_col=0,
                       float_precision="round_trip")
    fold.index = fold.index.astype(str)
    fold.columns = fold.columns.astype(str)
    summary = pd.read_csv(os.path.join(deg, f"DEG_summary_{tag}.tsv"), sep="\t", float_precision="round_trip")
    summary["population"] = summary["population"].astype(str)
    po_path = os.path.join(deg, f"DEG_pooled_overall_{tag}.tsv")
    cr_path = os.path.join(deg, f"DEG_coreg_pooled_{tag}.tsv")
    pooled = pd.read_csv(po_path, sep="\t", index_col=0, float_precision="round_trip") if os.path.exists(po_path) else pd.DataFrame()
    coreg = pd.read_csv(cr_path, sep="\t", float_precision="round_trip") if os.path.exists(cr_path) else pd.DataFrame()
    _, _, pops, _ = _read_heatmap_tsv(heats[0])
    case = str(detailed["case_label"].iloc[0]) if "case_label" in detailed and len(detailed) else tag.split("_vs_", 1)[0]
    control = (str(detailed["control_label"].iloc[0]) if "control_label" in detailed and len(detailed)
               else tag.split("_vs_", 1)[-1])
    return {"detailed_deg": detailed, "assigned_groups": assigned, "fold_matrix": fold, "summary_per_population": summary,
            "pooled_overall": pooled, "coreg_pooled": coreg, "population_order": pops, "lineage_order": list(pops),
            "case_label": case, "control_label": control, "alpha": float(alpha), "use_rawp": bool(use_rawp),
            "tag": tag, "population_col": population_col, "heatmap_tsv": heats[0], "comparison_dir": comparison_dir}


def _store_hits(store, alpha, fc):
    """(gene, population) pairs meeting the run's own hit rule (_assign_de_groups: sig < alpha and |log2FC| > log2 fc),
    and the number of detailed rows that do not meet it."""
    d = store["detailed_deg"]
    metric = d["pval"] if store["use_rawp"] else d["fdr"]
    ok = (metric.astype(float) < alpha) & (d["log2fc"].astype(float).abs() > np.log2(float(fc)))
    return d.loc[ok, ["gene", "population", "log2fc"]].assign(sig=metric[ok].astype(float).to_numpy()), int((~ok).sum())


def main_matched_heatmaps(argv):
    """matched-heatmaps: genes significant in the same cell state in two finished comparisons, drawn for both with
    build_fixed_order_heatmap in the REFERENCE comparison's row order, restricted to cell states tested in both, on one
    shared colour limit."""
    ap = argparse.ArgumentParser(
        prog="cellHarmony_differential matched-heatmaps",
        description="Two side-by-side fixed-order heatmaps (reference, query) of the genes that are differential in the "
                    "same cell state in both comparisons. Rows follow the reference comparison's own grouping and "
                    "ranking; columns are the cell states tested in both; both share one colour limit.")
    ap.add_argument("--reference_dir", required=True, help="finished comparison folder <outdir>/<case>_vs_<control> (row order)")
    ap.add_argument("--query_dir", required=True, help="finished comparison folder drawn in the reference row order")
    ap.add_argument("--alpha", type=float, default=0.05, help="the runs' significance threshold (default 0.05)")
    ap.add_argument("--fc", type=float, default=1.2, help="the runs' fold-change threshold (default 1.2)")
    ap.add_argument("--use_rawp", action="store_true", help="the runs used raw P instead of FDR")
    ap.add_argument("--direction", choices=["same", "any"], default="same",
                    help="same: a match needs the same sign in both comparisons (default); any: sign ignored")
    ap.add_argument("--value_quantile", type=float, default=0.95,
                    help="shared colour limit = this quantile of |log2FC| over both displayed matrices, rounded up to 0.25")
    ap.add_argument("--value_limit", type=float, default=None, help="fixed shared colour limit (overrides --value_quantile)")
    ap.add_argument("--reference_label", default=None, help="column suffix for the reference half of the side-by-side "
                                                             "heatmap (default: the reference case label)")
    ap.add_argument("--query_label", default=None, help="column suffix for the query half (default: the query case label)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    os.makedirs(a.outdir, exist_ok=True)
    ref = load_gene_store_from_run(a.reference_dir, a.alpha, a.use_rawp)
    qry = load_gene_store_from_run(a.query_dir, a.alpha, a.use_rawp)
    if ref["population_col"] != qry["population_col"]:
        raise ValueError(f"population columns differ: {ref['population_col']} vs {qry['population_col']}")
    population_col = ref["population_col"]

    # Golden check: each loader must rebuild its run's own heatmap TSV exactly before it is used.
    check_dir = os.path.join(a.outdir, "loader_validation")
    os.makedirs(check_dir, exist_ok=True)
    validation = {}
    for role, store in (("reference", ref), ("query", qry)):
        out_tsv = f"rebuilt_{store['tag']}.tsv"
        build_fixed_order_heatmap(dict(store), check_dir, population_col, a.fc,
                                  heatmap_png=f"rebuilt_{store['tag']}.pdf", heatmap_tsv=out_tsv)
        b0, g0, p0, v0 = _read_heatmap_tsv(store["heatmap_tsv"])
        b1, g1, p1, v1 = _read_heatmap_tsv(os.path.join(check_dir, out_tsv))
        # build_fixed_order_heatmap sorts key_p with an unstable sort whose order among EXACT ties differs between
        # CPUs (numpy SIMD quicksort). The rebuild must match the run's heatmap in genes, columns, row blocks, every
        # value, and the row-by-row sequence of (block, key_p); only genes sharing (block, key_p) may be permuted.
        key = store["assigned_groups"].drop_duplicates("gene").set_index("gene")["key_p"].to_dict()
        rank0 = [(b, key.get(g, g)) for b, g in zip(b0, g0)]
        rank1 = [(b, key.get(g, g)) for b, g in zip(b1, g1)]
        same_rows = p0 == p1 and sorted(g0) == sorted(g1) and b0 == b1 and rank0 == rank1
        row1 = {g: i for i, g in enumerate(g1)}
        same_values = same_rows and bool(np.array_equal(v0, v1[[row1[g] for g in g0]], equal_nan=True))
        permuted = int(sum(a != b for a, b in zip(g0, g1)))
        validation[role] = dict(tag=store["tag"], rows=len(g0), columns=len(p0), identical=same_rows and same_values,
                                rows_permuted_within_exact_key_p_ties=permuted)
        if not (same_rows and same_values):
            raise AssertionError(f"{role} heatmap rebuilt from saved tables differs from {store['heatmap_tsv']}")

    tested = lambda s: set(s["summary_per_population"].loc[s["summary_per_population"]["tested_genes"] > 0, "population"])
    shared = [p for p in ref["population_order"] if p in tested(ref) and p in tested(qry)]
    if not shared:
        raise ValueError("no cell state was tested in both comparisons")
    hr, bad_r = _store_hits(ref, a.alpha, a.fc)
    hq, bad_q = _store_hits(qry, a.alpha, a.fc)
    hr, hq = hr[hr.population.isin(shared)], hq[hq.population.isin(shared)]
    pairs = hr.merge(hq, on=["gene", "population"], suffixes=("_reference", "_query"))
    pairs["same_sign"] = np.sign(pairs.log2fc_reference) == np.sign(pairs.log2fc_query)
    matched = pairs[pairs.same_sign] if a.direction == "same" else pairs
    genes_set = set(matched.gene)
    if not genes_set:
        raise ValueError("no gene is differential in the same cell state in both comparisons")

    _, full_genes, _, _ = _read_heatmap_tsv(ref["heatmap_tsv"])
    missing = sorted(genes_set - set(full_genes))
    if missing:
        raise AssertionError(f"{len(missing)} matched genes are absent from the reference heatmap: {missing[:10]}")
    sub_assigned = ref["assigned_groups"][ref["assigned_groups"].gene.isin(genes_set)].copy()
    # build_fixed_order_heatmap ranks rows by key_p with an unstable sort, and key_p ties (often P = 0 with cells as
    # replicates) would reorder on a subset. key_p only orders rows, so set it to each gene's row position in the
    # reference heatmap: the subset then keeps the reference heatmap's exact order.
    position = {g: float(i) for i, g in enumerate(full_genes)}
    sub_assigned["key_p"] = sub_assigned["gene"].map(position)
    sub_detailed = ref["detailed_deg"][ref["detailed_deg"].gene.isin(genes_set)
                                       & ref["detailed_deg"].population.isin(shared)].copy()
    genes = [g for g in full_genes if g in genes_set]
    fold_r = ref["fold_matrix"].reindex(index=genes, columns=shared).astype(float)
    fold_q = qry["fold_matrix"].reindex(index=genes, columns=shared).astype(float)
    values = np.abs(np.concatenate([fold_r.to_numpy().ravel(), fold_q.to_numpy().ravel()]))
    values = values[np.isfinite(values)]
    vlim = (float(a.value_limit) if a.value_limit else
            max(float(np.ceil(np.quantile(values, a.value_quantile) / 0.25) * 0.25), float(np.log2(a.fc))))

    base = {k: ref[k] for k in ("pooled_overall", "coreg_pooled", "alpha", "use_rawp", "control_label")}
    base.update(assigned_groups=sub_assigned, population_order=list(shared), lineage_order=list(shared), value_limit=vlim)
    ref_label = f"{ref['case_label']} vs {ref['control_label']}"
    qry_label = f"{qry['case_label']} vs {qry['control_label']}, rows in {ref['case_label']} order"
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["svg.fonttype"] = "none"
    files, stores = {}, {}
    for role, store, fold, label, case in (("reference", ref, fold_r, ref_label, ref["case_label"]),
                                           ("query", qry, fold_q, qry_label, qry["case_label"])):
        s = dict(base, detailed_deg=sub_detailed.copy(), fold_matrix=fold, case_label=case, comparison_label=label,
                 title_prefix="Matched DEGs log2FC")
        stem = f"heatmap_matched_{NetPerspective.safe_component(case)}_by_{NetPerspective.safe_component(population_col)}"
        build_fixed_order_heatmap(s, a.outdir, population_col, a.fc, heatmap_png=stem + ".pdf", heatmap_tsv=stem + ".tsv",
                                  vector=True)
        files[role] = os.path.join(a.outdir, stem + ".tsv")
        stores[role] = s
    br, gr, pr, vr = _read_heatmap_tsv(files["reference"])
    bq, gq, pq, vq = _read_heatmap_tsv(files["query"])
    if gr != gq or br != bq or pr != pq:
        raise AssertionError("query heatmap rows or columns do not follow the reference heatmap")
    # A local gene whose key state is not shared has no block among the shared columns; the heatmap appends it to its
    # 'unassigned' block in the reference order. Every other row keeps the reference run's own order.
    local_key = sub_assigned[sub_assigned.group == "local"].set_index("gene")["population_or_pattern"]
    orphans = [g for g in genes if g in local_key.index and local_key[g] not in shared]
    expected = [g for g in genes if g not in orphans] + orphans
    if gr != expected:
        raise AssertionError("reference heatmap rows differ from the reference run's own order")
    if not np.allclose(vq, fold_q.reindex(index=gq, columns=pq).to_numpy(), equal_nan=True):
        raise AssertionError("query heatmap values are not the query run's log2FC")

    # Side by side in one heatmap: the reference's shared states, then the query's, same rows and colour limit. Local
    # genes keep their reference block, placed under the reference column of their key state.
    rl, ql = a.reference_label or ref["case_label"], a.query_label or qry["case_label"]
    if rl == ql:
        raise ValueError("--reference_label and --query_label must differ")
    col_r, col_q = {p: f"{p} | {rl}" for p in shared}, {p: f"{p} | {ql}" for p in shared}
    side_order = [col_r[p] for p in shared] + [col_q[p] for p in shared]
    side_assigned = sub_assigned.copy()
    is_local = side_assigned.group == "local"
    side_assigned.loc[is_local, "population_or_pattern"] = side_assigned.loc[is_local, "population_or_pattern"].map(
        lambda p: col_r.get(p, p))
    side_detailed = sub_detailed.copy()
    side_detailed["population"] = side_detailed["population"].map(lambda p: col_r.get(p, p))
    s = dict(base, assigned_groups=side_assigned, detailed_deg=side_detailed,
             fold_matrix=pd.concat([fold_r.rename(columns=col_r), fold_q.rename(columns=col_q)], axis=1),
             population_order=side_order, lineage_order=side_order, case_label=f"{rl} | {ql}",
             comparison_label=f"left {ref['case_label']}, right {qry['case_label']}, each vs {ref['control_label']}; "
                              f"rows in {ref['case_label']} order", title_prefix="Matched DEGs log2FC")
    stem = (f"heatmap_matched_side_by_side_{NetPerspective.safe_component(rl)}_{NetPerspective.safe_component(ql)}"
            f"_by_{NetPerspective.safe_component(population_col)}")
    build_fixed_order_heatmap(s, a.outdir, population_col, a.fc, heatmap_png=stem + ".pdf", heatmap_tsv=stem + ".tsv",
                              vector=True)
    files["side_by_side"] = os.path.join(a.outdir, stem + ".tsv")
    _, gs, ps, vs = _read_heatmap_tsv(files["side_by_side"])
    if gs != gr or ps != side_order:
        raise AssertionError("side-by-side heatmap rows or columns differ from the matched heatmaps")
    if not (np.array_equal(vs[:, :len(shared)], vr, equal_nan=True)
            and np.array_equal(vs[:, len(shared):], vq, equal_nan=True)):
        raise AssertionError("side-by-side heatmap values differ from the matched reference and query heatmaps")

    # Two-panel vector figure: the reference and the query heatmap, each drawn by build_fixed_order_heatmap into its
    # own axes of one figure. Both axes share one height and the same rows, so each gene sits at the same height.
    fig = plt.figure(figsize=(16.0, 4.6))
    panel_axes = {"reference": fig.add_axes([0.06, 0.11, 0.36, 0.70]), "query": fig.add_axes([0.56, 0.11, 0.36, 0.70])}
    panel_dir = os.path.join(a.outdir, "two_panel_tables")
    os.makedirs(panel_dir, exist_ok=True)
    for role, label in (("reference", rl), ("query", ql)):
        order_note = "" if role == "reference" else f"; rows in {ref['case_label']} order"
        s = dict(stores[role], detailed_deg=sub_detailed.copy(), title_prefix=label,
                 comparison_label=f"{(ref if role == 'reference' else qry)['case_label']} vs {ref['control_label']}"
                                  f"{order_note}")
        build_fixed_order_heatmap(s, panel_dir, population_col, a.fc, heatmap_png=f"panel_{role}.pdf",
                                  heatmap_tsv=f"panel_{role}.tsv", ax=panel_axes[role], vector=True)
    _, g_left, p_left, v_left = _read_heatmap_tsv(os.path.join(panel_dir, "panel_reference.tsv"))
    _, g_right, p_right, v_right = _read_heatmap_tsv(os.path.join(panel_dir, "panel_query.tsv"))
    if not (g_left == gr and g_right == gr and p_left == pr and p_right == pr
            and np.array_equal(v_left, vr, equal_nan=True) and np.array_equal(v_right, vq, equal_nan=True)):
        raise AssertionError("two-panel figure rows, columns or values differ from the matched heatmaps")
    if panel_axes["reference"].get_position().bounds[1::2] != panel_axes["query"].get_position().bounds[1::2]:
        raise AssertionError("the two panels differ in vertical position or height; rows would not align")
    panels = (f"heatmap_matched_side_by_side_panels_{NetPerspective.safe_component(rl)}_left_"
              f"{NetPerspective.safe_component(ql)}_right_by_{NetPerspective.safe_component(population_col)}")
    fig.savefig(os.path.join(a.outdir, panels + ".pdf"), bbox_inches="tight", pad_inches=0.05)
    plt.close(fig)
    files["side_by_side_panels"] = os.path.join(a.outdir, panels + ".pdf")

    tag_r, tag_q = ref["tag"], qry["tag"]
    table = pairs.rename(columns={"sig_reference": f"sig_{tag_r}", "sig_query": f"sig_{tag_q}",
                                  "log2fc_reference": f"log2fc_{tag_r}", "log2fc_query": f"log2fc_{tag_q}"})
    table["included"] = table["same_sign"] if a.direction == "same" else True
    table.sort_values(["included", "population", "gene"], ascending=[False, True, True]).to_csv(
        os.path.join(a.outdir, "matched_gene_cell_state_pairs.tsv"), sep="\t", index=False)
    summary = dict(
        tool="altanalyze3.components.cellHarmony.cellHarmony_differential matched-heatmaps", argv=list(argv),
        args=vars(a), reference=tag_r, query=tag_q, population_col=population_col, loader_validation=validation,
        states_tested_reference=len(tested(ref)), states_tested_query=len(tested(qry)), shared_states=shared,
        hits_reference_all_states=int(len(_store_hits(ref, a.alpha, a.fc)[0])),
        hits_query_all_states=int(len(_store_hits(qry, a.alpha, a.fc)[0])),
        hits_reference_shared_states=int(len(hr)), hits_query_shared_states=int(len(hq)),
        detailed_rows_failing_hit_rule=dict(reference=bad_r, query=bad_q),
        pairs_same_state=int(len(pairs)), pairs_same_sign=int(pairs.same_sign.sum()),
        pairs_opposite_sign=int((~pairs.same_sign).sum()), genes_drawn=len(genes),
        genes_in_unassigned_block_key_state_not_shared=len(orphans),
        row_order_source=ref["heatmap_tsv"],
        value_limit=vlim, value_quantile=a.value_quantile,
        saturated_fraction=dict(reference=float(np.mean(np.abs(vr[np.isfinite(vr)]) >= vlim)),
                                query=float(np.mean(np.abs(vq[np.isfinite(vq)]) >= vlim))),
        outputs=files)
    with open(os.path.join(a.outdir, "matched_heatmaps_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[matched-heatmaps] {tag_r} x {tag_q}: {len(shared)} shared states, {len(pairs)} same-state pairs "
          f"({int(pairs.same_sign.sum())} same sign), {len(genes)} genes drawn, colour limit +/-{vlim}")
    return summary


def main_deg_venn(argv):
    """deg-venn: two-set Venn of the unique DEGs (any cell state) of two finished comparisons; the intersection counts
    genes differential in both with at least one shared direction; each gene counts once."""
    ap = argparse.ArgumentParser(prog="cellHarmony_differential deg-venn",
                                 description="Venn diagram of unique genes differential in a reference and a query "
                                             "comparison, with a directional intersection.")
    ap.add_argument("--reference_dir", required=True, help="finished comparison folder <outdir>/<case>_vs_<control>")
    ap.add_argument("--query_dir", required=True, help="finished comparison folder <outdir>/<case>_vs_<control>")
    ap.add_argument("--reference_label", default=None)
    ap.add_argument("--query_label", default=None)
    ap.add_argument("--alpha", type=float, default=0.05, help="the runs' significance threshold (default 0.05)")
    ap.add_argument("--fc", type=float, default=1.2, help="the runs' fold-change threshold (default 1.2)")
    ap.add_argument("--use_rawp", action="store_true")
    ap.add_argument("--name", required=True, help="tag for the output file names")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    import matplotlib.pyplot as _plt
    from matplotlib.patches import Circle
    os.makedirs(a.outdir, exist_ok=True)
    ref = load_gene_store_from_run(a.reference_dir, a.alpha, a.use_rawp)
    qry = load_gene_store_from_run(a.query_dir, a.alpha, a.use_rawp)
    rl, ql = a.reference_label or ref["case_label"], a.query_label or qry["case_label"]
    hr, bad_r = _store_hits(ref, a.alpha, a.fc)
    hq, bad_q = _store_hits(qry, a.alpha, a.fc)

    def directions(h):
        d = h.assign(direction=np.where(h.log2fc > 0, "up", "down"))
        return (d.groupby("gene")["direction"].agg(lambda s: ",".join(sorted(set(s)))),
                d.groupby("gene")["population"].agg(lambda s: ",".join(sorted(set(map(str, s))))))

    dir_r, st_r = directions(hr)
    dir_q, st_q = directions(hq)
    genes_r, genes_q = set(dir_r.index), set(dir_q.index)
    both = genes_r & genes_q
    overlap = {g for g in both if set(dir_r[g].split(",")) & set(dir_q[g].split(","))}
    opposite = both - overlap
    only_r, only_q = genes_r - genes_q, genes_q - genes_r
    if len(only_r) + len(overlap) + len(opposite) != len(genes_r) or len(only_q) + len(overlap) + len(opposite) != len(genes_q):
        raise AssertionError("Venn regions do not partition the gene sets")
    region = {**{g: f"{rl} only" for g in only_r}, **{g: f"{ql} only" for g in only_q},
              **{g: "both, same direction" for g in overlap}, **{g: "both, opposite direction only" for g in opposite}}
    table = pd.DataFrame({"gene": sorted(region)})
    table["region"] = table.gene.map(region)
    table[f"{rl}_directions"] = table.gene.map(dir_r)
    table[f"{ql}_directions"] = table.gene.map(dir_q)
    table[f"{rl}_cell_states"] = table.gene.map(st_r)
    table[f"{ql}_cell_states"] = table.gene.map(st_q)
    tag = NetPerspective.safe_component(a.name)
    table.to_csv(os.path.join(a.outdir, f"{tag}_venn_genes.tsv"), sep="\t", index=False)

    _plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42, "font.family": "sans-serif",
                          "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"]})
    fig = _plt.figure(figsize=(5.2, 4.6))
    ax = fig.add_axes([0.04, 0.30, 0.92, 0.62])
    for cx, col in ((-0.55, "#C0392B"), (0.55, "#2471A3")):
        ax.add_patch(Circle((cx, 0.0), 1.0, facecolor=(*matplotlib.colors.to_rgb(col), 0.25), edgecolor=col,
                            linewidth=1.0, clip_on=False))
    ax.text(-1.0, 0.0, f"{len(only_r):,}", ha="center", va="center", fontsize=11)
    ax.text(1.0, 0.0, f"{len(only_q):,}", ha="center", va="center", fontsize=11)
    ax.text(0.0, 0.0, f"{len(overlap):,}", ha="center", va="center", fontsize=11, fontweight="bold")
    ax.text(-0.95, 1.12, f"{rl}\n{len(genes_r):,} DEGs", ha="center", va="bottom", fontsize=8, color="#C0392B")
    ax.text(0.95, 1.12, f"{ql}\n{len(genes_q):,} DEGs", ha="center", va="bottom", fontsize=8, color="#2471A3")
    ax.text(0.0, -1.18, f"In both with opposite direction only (not in the overlap): {len(opposite):,}",
            ha="center", va="top", fontsize=7)
    ax.set_xlim(-1.7, 1.7)
    ax.set_ylim(-1.35, 1.55)
    ax.set_aspect("equal")
    ax.axis("off")
    n_states_r = int((ref["summary_per_population"].tested_genes > 0).sum())
    n_states_q = int((qry["summary_per_population"].tested_genes > 0).sum())
    legend = (f"{rl} and {ql} share {len(overlap):,} genes changed in the same direction versus {ref['control_label']}. "
              f"Each circle holds the unique genes differential in any cell state of one comparison "
              f"(cellHarmony-differential, {'raw P' if a.use_rawp else 'BH FDR'} < {a.alpha} and |fold change| > {a.fc}); "
              f"a gene up in one state and down in another counts once, and the centre counts genes differential in "
              f"both comparisons with at least one shared direction. Circles are not drawn to scale. "
              f"Cell states tested: {rl} {n_states_r}, {ql} {n_states_q}; genes in states tested in only one "
              f"comparison can only fall in that comparison's circle.")
    import textwrap as _tw
    fig.text(0.04, 0.02, "\n".join(_tw.wrap(legend, 105)), ha="left", va="bottom", fontsize=5.6)
    out_pdf = os.path.join(a.outdir, f"{tag}_venn.pdf")
    fig.savefig(out_pdf)
    _plt.close(fig)
    summary = dict(tool="altanalyze3.components.cellHarmony.cellHarmony_differential deg-venn", argv=list(argv),
                   args=vars(a), reference=ref["tag"], query=qry["tag"], reference_genes=len(genes_r),
                   query_genes=len(genes_q), reference_only=len(only_r), query_only=len(only_q),
                   both_same_direction=len(overlap), both_opposite_direction_only=len(opposite),
                   states_tested_reference=n_states_r, states_tested_query=n_states_q,
                   detailed_rows_failing_hit_rule=dict(reference=bad_r, query=bad_q), outputs=[out_pdf])
    with open(os.path.join(a.outdir, f"{tag}_venn_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"[deg-venn] {a.name}: {rl} {len(genes_r)} | {ql} {len(genes_q)} | same direction {len(overlap)} | "
          f"opposite only {len(opposite)} | {rl} only {len(only_r)} | {ql} only {len(only_q)}")
    return summary


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "deg-venn":
        return main_deg_venn(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "splicing-heatmap":
        return main_splicing_heatmap(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "splicing-heatmap-subset":
        return main_splicing_heatmap_subset(sys.argv[2:])
    if len(sys.argv) > 1 and sys.argv[1] == "matched-heatmaps":
        return main_matched_heatmaps(sys.argv[2:])
    ap = argparse.ArgumentParser(description="cellHarmony differential analysis and (optional) pseudobulk generation.")
    ap.add_argument("--h5ad", required=True, help="Input h5ad with aligned annotations")
    ap.add_argument(
        "--covariates",
        required=False,
        help="TSV containing either [Sample, Condition] or [Library, Sample, Condition]",
    )
    ap.add_argument(
        "--library_col",
        default="Library",
        help="obs/covariate column for library IDs when using three-column covariates (default: Library)",
    )
    ap.add_argument("--sample_col", default="Sample", help="sample ID column in covariates/adata.obs (default: Sample)")
    ap.add_argument("--covariate_col", default="Condition", help="condition/covariate column in covariates (default: Condition)")
    ap.add_argument("--population_col", required=True, help="obs column with projected cell populations (matches reference ref_name)")
    ap.add_argument("--comparisons", required=True, help="Semicolon-separated CASE|CONTROL pairs, e.g. 'breast-cancer|wild-type;A|B'")
    ap.add_argument("--method", choices=["wilcoxon", "t-test", "t-test_overestim_var", "logreg"], default="wilcoxon",
                    help="Scanpy rank_genes_groups method for single-cell mode. Pseudobulk/perturb-screen mode uses the moderated t-test branch.")
    ap.add_argument("--alpha", type=float, default=0.05, help="FDR threshold (default: 0.05)")
    ap.add_argument("--fc", type=float, default=1.2, help="Fold-change threshold (absolute, default: 1.2)")
    ap.add_argument("--min_cells_per_group", type=int, default=20, help="SINGLE-CELL mode only: minimum cells per group per population (default: 20; auto-relaxed to 4 if total<200). Ignored under --make_pseudobulk, which gates on --min_replicates_per_group instead.")
    ap.add_argument("--min_replicates_per_group", type=int, default=2, help="PSEUDOBULK mode: minimum pseudobulk replicates (samples) per group per population (default: 2, which is the floor the moderated t-test itself requires). A population below this is skipped entirely and reports 0 tested genes.")
    ap.add_argument("--cell_state_override", default=None, metavar="FILE",
                    help=(
                        "SUPPLEMENT: a table pairing a disease-only cell state with a named "
                        "normal state, so the state can be tested at all. cellHarmony "
                        "normally compares a state against itself across two arms, so a "
                        "state absent from the control arm is skipped and yields no "
                        "differential, no network and no pathway result. Tab or comma "
                        "separated with a header holding disease_state and reference_state; "
                        "any further column, for example source, is carried into the "
                        "manifest. Each pairing runs the SAME moderated t-test and appears "
                        "as population '<disease>__vs__<reference>'. Standard results are "
                        "untouched."))
    ap.add_argument("--make_pseudobulk", action="store_true", help="If set, compute pseudobulks per (population×sample)")
    ap.add_argument("--pseudobulk_min_cells", type=int, default=10, help="Minimum cells per pseudobulk group (default: 10)")
    ap.add_argument("--perturb_screen", action="store_true", help="Run perturbation-screen mode with bootstrapped metacells per (cell type × perturb target).")
    ap.add_argument("--perturb_target", default=None, help="obs column specifying the perturbation target / guide / feature for perturb-screen mode.")
    ap.add_argument("--perturb_cells_per_metacell", type=int, default=10, help="Number of cells sampled with replacement for each perturbation metacell (default: 10)")
    ap.add_argument("--perturb_metacell_replicates", type=int, default=50, help="Number of bootstrapped metacells per (cell type × perturb target) tuple (default: 50)")
    ap.add_argument("--perturb_random_seed", type=int, default=0, help="Random seed for perturbation metacell bootstrapping (default: 0)")
    ap.add_argument("--use_rawp", action="store_true", help="Use raw p-values instead of FDR for significance filtering")
    ap.add_argument("--goelite_species", default=None, help="Run GO-Elite with species (e.g. human or mouse)")
    ap.add_argument(
        "--grn_species",
        default=None,
        help="Species for GRN interaction loading (human or mouse). Defaults to --goelite_species when omitted.",
    )
    ap.add_argument("--goelite_obo", default=None, help="GO .obo path or URL (optional)")
    ap.add_argument("--goelite_gaf", default=None, help="GOA .gaf path or URL (optional)")
    ap.add_argument("--goelite_cache_dir", default=None, help="Optional GO-Elite cache directory")
    ap.add_argument("--goelite_min_term_size", type=int, default=5, help="GO-Elite minimum term size (default: 5)")
    ap.add_argument("--goelite_max_term_size", type=int, default=2000, help="GO-Elite maximum term size (default: 2000)")
    ap.add_argument("--outdir", default="cellHarmony_DE_out", help="Output directory (default: cellHarmony_DE_out)")
    ap.add_argument("--skip_grn", action="store_true", help="Skip interaction network (GRN) generation")
    ap.add_argument(
        "--skip_deg_h5ad",
        action="store_true",
        help=(
            "Skip writing differentials_only_<tag>.h5ad. That object repeats the expression "
            "matrix of the significant genes and reaches hundreds of megabytes a run, which "
            "a large contrast sweep cannot store. The DEG_*.tsv tables carry every statistic."
        ),
    )
    args = ap.parse_args()

    # Read the disease-to-normal pairings once, before any comparison runs, so a bad
    # file fails immediately rather than after the first differential.
    _cell_state_override = load_cell_state_override(
        getattr(args, "cell_state_override", None))
    if args.grn_species is None and args.goelite_species is not None:
        args.grn_species = args.goelite_species

    if args.perturb_screen and not args.perturb_target:
        print("[ERROR] --perturb_target is required when --perturb_screen is set.", file=sys.stderr)
        sys.exit(1)
    if not args.perturb_screen and not args.covariates:
        print("[ERROR] --covariates is required unless --perturb_screen is set.", file=sys.stderr)
        sys.exit(1)
    if args.perturb_screen and args.make_pseudobulk:
        print("[INFO] Ignoring --make_pseudobulk because perturb-screen mode creates perturbation metacells automatically.")

    comps = parse_comparisons_arg(args.comparisons)
    if len(comps) == 0:
        print("[ERROR] No valid comparisons parsed from --comparisons.", file=sys.stderr)
        sys.exit(1)

    base_outdir = args.outdir
    os.makedirs(base_outdir, exist_ok=True)
    pseudobulk_dir = os.path.join(base_outdir, "pseudobulk")
    log_dir = os.path.join(base_outdir, "logs")

    os.makedirs(log_dir, exist_ok=True)
    if args.make_pseudobulk:
        os.makedirs(pseudobulk_dir, exist_ok=True)
    goelite_download_dir = None
    if args.goelite_species:
        from altanalyze3.components.goelite.resources import resolve_species_cache_dir
        normalized_species = _normalize_goelite_species(args.goelite_species)
        goelite_species_dir = resolve_species_cache_dir(normalized_species, args.goelite_cache_dir)
        goelite_download_dir = os.path.join(str(goelite_species_dir), "downloads")
        obo_local, obo_url = _resolve_goelite_target(args.goelite_obo, goelite_download_dir, "go-basic.obo")
        gaf_local, gaf_url = _resolve_goelite_target(args.goelite_gaf, goelite_download_dir, "goa.gaf.gz")
        missing = []
        if obo_url and (not os.path.isfile(obo_local) or os.path.getsize(obo_local) == 0):
            missing.append(("obo", obo_url, obo_local))
        if gaf_url and (not os.path.isfile(gaf_local) or os.path.getsize(gaf_local) == 0):
            missing.append(("gaf", gaf_url, gaf_local))
        if args.goelite_obo and not obo_url and not os.path.isfile(args.goelite_obo):
            print(f"[WARN] GO-Elite OBO path not found: {args.goelite_obo}")
            args.goelite_species = None
        if args.goelite_gaf and not gaf_url and not os.path.isfile(args.goelite_gaf):
            print(f"[WARN] GO-Elite GAF path not found: {args.goelite_gaf}")
            args.goelite_species = None
        if args.goelite_species and missing:
            if _prompt_goelite_download(missing):
                for label, url, dest in missing:
                    _download_goelite_resource(url, goelite_download_dir, os.path.basename(dest))
            else:
                args.goelite_species = None
        if args.goelite_species and not args.goelite_obo and not args.goelite_gaf:
            species_key = _normalize_goelite_species(args.goelite_species)
            try:
                from altanalyze3.components.goelite.resources import load_cached_resources, SPECIES_CONFIG, GO_ONTOLOGY_URL
                load_cached_resources(species_key, cache_dir=args.goelite_cache_dir)
            except Exception:
                from urllib.parse import urlparse
                default_obo_url = GO_ONTOLOGY_URL
                default_gaf_url = None
                if species_key in SPECIES_CONFIG:
                    default_gaf_url = SPECIES_CONFIG[species_key]["gaf_url"]
                defaults = []
                if default_obo_url:
                    obo_name = os.path.basename(urlparse(default_obo_url).path) or "go-basic.obo"
                    defaults.append(("obo", default_obo_url, os.path.join(goelite_download_dir, obo_name)))
                if default_gaf_url:
                    gaf_name = os.path.basename(urlparse(default_gaf_url).path) or "goa.gaf.gz"
                    defaults.append(("gaf", default_gaf_url, os.path.join(goelite_download_dir, gaf_name)))
                if defaults:
                    if _prompt_goelite_download(defaults):
                        for label, url, dest in defaults:
                            downloaded = _download_goelite_resource(url, goelite_download_dir, os.path.basename(dest))
                            if label == "obo":
                                args.goelite_obo = downloaded
                            elif label == "gaf":
                                args.goelite_gaf = downloaded
                    else:
                        args.goelite_species = None
        args.goelite_obo = obo_local if obo_url else args.goelite_obo
        args.goelite_gaf = gaf_local if gaf_url else args.goelite_gaf

    timestamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    log_path = os.path.join(log_dir, f"cellHarmony-differential_{timestamp}.log")
    log_file = open(log_path, "w")
    stdout_orig, stderr_orig = sys.stdout, sys.stderr
    sys.stdout = Tee(stdout_orig, log_file)
    sys.stderr = Tee(stderr_orig, log_file)

    try:
        log_file.write("# cellHarmony differential run parameters\n")
        log_file.write(f"command = {' '.join(sys.argv)}\n")
        for key, value in sorted(vars(args).items()):
            log_file.write(f"{key} = {value}\n")
        log_file.write("\n")
        log_file.flush()

        interactions_df = None
        if not args.skip_grn:
            try:
                interactions_df = NetPerspective.load_interaction_data(species=args.grn_species)
            except Exception as ex:
                print(f"[WARN] Unable to load interaction data for GRN export: {ex}")
                args.skip_grn = True

        # Step 1: load + merge covariates
        if args.perturb_screen:
            print("[INFO] Loading perturbation AnnData without external covariate merging...")
            adata = load_h5ad_for_perturb_screen(args.h5ad)
            if args.population_col not in adata.obs.columns:
                raise ValueError(f"'{args.population_col}' not found in adata.obs")
            if args.perturb_target not in adata.obs.columns:
                raise ValueError(f"'{args.perturb_target}' not found in adata.obs")
            print(
                "[INFO] Building bootstrapped perturbation metacells per ({} × {}).".format(
                    args.population_col, args.perturb_target
                )
            )
            source_adata = adata
            adata, _, _ = compute_bootstrapped_perturb_metacells(
                adata,
                population_col=args.population_col,
                perturb_target_col=args.perturb_target,
                min_cells_per_group=int(args.min_cells_per_group),
                cells_per_metacell=int(args.perturb_cells_per_metacell),
                metacell_replicates=int(args.perturb_metacell_replicates),
                random_state=int(args.perturb_random_seed),
                outdir=pseudobulk_dir,
            )
            de_covariate_col = args.perturb_target
            per_comparison_min_cells = 2
        else:
            print("[INFO] Loading h5ad and merging covariates...")
            adata = load_and_merge_covariates(args.h5ad, args.covariates, args.library_col, args.sample_col, args.covariate_col)
            source_adata = None
            de_covariate_col = args.covariate_col
            per_comparison_min_cells = int(args.min_cells_per_group)

        # Optional Step 3: standard pseudobulk
        if (not args.perturb_screen) and args.make_pseudobulk:
            print("[INFO] Computing pseudobulks per ({} × {}).".format(args.population_col, args.sample_col))
            _, pb_h5ad = compute_pseudobulk_per_population(
                adata,
                population_col=args.population_col,
                sample_col=args.sample_col,
                covariate_col=args.covariate_col,
                min_cells=int(args.pseudobulk_min_cells),
                outdir=pseudobulk_dir
            )
            adata = ad.read_h5ad(pb_h5ad)

        base_pop_order = _extract_lineage_order(adata, args.population_col)
        if not base_pop_order:
            base_pop_order = _ordered_categories_from_obs(adata.obs, args.population_col)

        background_genes = None
        if args.goelite_species:
            background_genes = adata.var_names.astype(str)
            if "gene_symbols" in adata.var.columns:
                background_genes = adata.var["gene_symbols"].astype(str)
            elif "features" in adata.var.columns:
                background_genes = adata.var["features"].astype(str)

        comp_results = []

        # Step 4–6 per comparison
        for case_label, control_label in comps:
            tag = "{}_vs_{}".format(str(case_label), str(control_label)).replace(" ", "_")
            safe_tag = NetPerspective.safe_component(tag)
            comparison_root = os.path.join(base_outdir, safe_tag)
            heatmap_dir = os.path.join(comparison_root, "heatmaps")
            deg_dir = os.path.join(comparison_root, "DEGs")
            cellfreq_dir = os.path.join(comparison_root, "cell-frequency")
            goelite_dir = os.path.join(comparison_root, "GeneSetEnrichment")

            os.makedirs(comparison_root, exist_ok=True)
            for path in (heatmap_dir, deg_dir, cellfreq_dir):
                os.makedirs(path, exist_ok=True)
            if args.goelite_species:
                os.makedirs(goelite_dir, exist_ok=True)

            print("[INFO] Differential analysis: {} vs {}.".format(case_label, control_label))

            all_pops = sorted(adata.obs[args.population_col].unique())
            print(f"[INFO] Running differential expression across {len(all_pops)} populations...")

            pbar = tqdm(
                total=len(all_pops),
                desc="Running DE per population",
                ncols=100,
                dynamic_ncols=True,
                position=0,
                leave=True
            )

            def progress_callback():
                pbar.update(1)
                pbar.refresh()

            de_store = run_de_for_comparisons(
                adata=adata,
                population_col=args.population_col,
                covariate_col=de_covariate_col,
                case_label=case_label,
                control_label=control_label,
                method=args.method,
                alpha=float(args.alpha),
                fc_thresh=float(args.fc),
                min_cells_per_group=int(per_comparison_min_cells),
                min_replicates_per_group=int(args.min_replicates_per_group),
                cell_state_override=_cell_state_override,
                use_rawp=args.use_rawp,
                progress_callback=progress_callback
            )

            pbar.close()
            sys.stdout.flush()

            if adata.uns.get("modality") == "cell_communication":
                from altanalyze3.components.fastComm.differential_report import write_store
                metric = "rawp" if args.use_rawp else "adjp"
                workbook = os.path.join(deg_dir, f"fastComm_{safe_tag}_{metric}_{args.alpha:g}.xlsx")
                write_store(workbook, de_store, use_rawp=args.use_rawp, alpha=float(args.alpha))
                print(f"[fastComm] Differential predictions saved to {workbook}")

            pop_order = _extract_lineage_order(adata, args.population_col)
            if pop_order:
                print(f"[INFO] Using lineage order from h5ad (n={len(pop_order)} populations).")
            else:
                detailed = de_store.get("detailed_deg")
                if detailed is not None and "population_or_pattern" in detailed.columns:
                    pop_order = sorted(detailed["population_or_pattern"].astype(str).unique().tolist())
                else:
                    pop_order = []
                if hasattr(adata, "uns") and "lineage_order" in adata.uns:
                    print(f"[WARN] lineage_order present but mismatched with '{args.population_col}'; using alphabetical order.")
                else:
                    print("[WARN] 'lineage_order' not found in h5ad; using alphabetical order.")

            # ----------------------------- Cell frequency plots ----------------------------- #
            if not args.perturb_screen:
                case_name = str(case_label)
                control_name = str(control_label)
                _write_cell_frequency_plots(
                    adata=adata,
                    population_col=args.population_col,
                    covariate_col=de_covariate_col,
                    conditions=[control_name, case_name],
                    outdir=cellfreq_dir,
                    comparison_label=f"{case_name} vs {control_name}",
                    comparison_prefix=tag,
                    pop_order=pop_order,
                )

            goelite_payload = None
            if args.goelite_species and not args.perturb_screen:
                goelite_subdir = goelite_dir
                print(f"[INFO] GO-Elite: starting for {tag} (output: {goelite_subdir})")
                goelite_payload = run_goelite_for_clusters(
                    de_store=de_store,
                    background_genes=background_genes,
                    outdir=goelite_subdir,
                    comparison_tag=tag,
                    species=args.goelite_species,
                    obo_path=args.goelite_obo,
                    gaf_path=args.goelite_gaf,
                    cache_dir=args.goelite_cache_dir,
                    download_dir=goelite_download_dir,
                    min_term_size=args.goelite_min_term_size,
                    max_term_size=args.goelite_max_term_size,
                )
                if goelite_payload and goelite_payload.get("runner") and goelite_payload.get("prepared"):
                    goelite_up_dir = os.path.join(goelite_dir, "up-regulated")
                    goelite_down_dir = os.path.join(goelite_dir, "down-regulated")
                    run_goelite_for_clusters_directional(
                        de_store=de_store,
                        background_genes=background_genes,
                        outdir=goelite_up_dir,
                        comparison_tag=f"{tag}_up",
                        species=args.goelite_species,
                        direction="up",
                        runner=goelite_payload["runner"],
                        prepared=goelite_payload["prepared"],
                        obo_path=args.goelite_obo,
                        gaf_path=args.goelite_gaf,
                        cache_dir=args.goelite_cache_dir,
                        download_dir=goelite_download_dir,
                        min_term_size=args.goelite_min_term_size,
                        max_term_size=args.goelite_max_term_size,
                    )
                    run_goelite_for_clusters_directional(
                        de_store=de_store,
                        background_genes=background_genes,
                        outdir=goelite_down_dir,
                        comparison_tag=f"{tag}_down",
                        species=args.goelite_species,
                        direction="down",
                        runner=goelite_payload["runner"],
                        prepared=goelite_payload["prepared"],
                        obo_path=args.goelite_obo,
                        gaf_path=args.goelite_gaf,
                        cache_dir=args.goelite_cache_dir,
                        download_dir=goelite_download_dir,
                        min_term_size=args.goelite_min_term_size,
                        max_term_size=args.goelite_max_term_size,
                    )

            heat_png = "heatmap_{}_by_{}.pdf".format(tag, args.population_col)
            heat_tsv = "heatmap_{}_by_{}.tsv".format(tag, args.population_col)
            build_fixed_order_heatmap(
                de_store,
                heatmap_dir,
                args.population_col,
                float(args.fc),
                heatmap_png=heat_png,
                heatmap_tsv=heat_tsv,
                goelite_payload=goelite_payload,
                show_go_terms=bool(goelite_payload),
            )

            if not args.skip_deg_h5ad:
                out_h5ad = os.path.join(deg_dir, "differentials_only_{}.h5ad".format(tag))
                write_differentials_only_h5ad(adata, de_store, out_h5ad)

            det = de_store["detailed_deg"]
            summ = de_store["summary_per_population"]
            assign = de_store["assigned_groups"]
            po = de_store["pooled_overall"]
            cr = de_store["coreg_pooled"]

            det_path = os.path.join(deg_dir, "DEG_detailed_{}.tsv".format(tag))
            summ_path = os.path.join(deg_dir, "DEG_summary_{}.tsv".format(tag))
            assign_path = os.path.join(deg_dir, "DEG_assigned_groups_{}.tsv".format(tag))
            po_path = os.path.join(deg_dir, "DEG_pooled_overall_{}.tsv".format(tag))
            cr_path = os.path.join(deg_dir, "DEG_coreg_pooled_{}.tsv".format(tag))

            if not det.empty:
                det.to_csv(det_path, sep="\t", index=False)
                print("[INFO] Wrote {}".format(det_path))
            if not summ.empty:
                summ.to_csv(summ_path, sep="\t", index=False)
                print("[INFO] Wrote {}".format(summ_path))
            if not assign.empty:
                assign.to_csv(assign_path, sep="\t", index=False)
                print("[INFO] Wrote {}".format(assign_path))
            if po is not None and not po.empty:
                po.to_csv(po_path, sep="\t")
                print("[INFO] Wrote {}".format(po_path))
            if cr is not None and not cr.empty:
                cr.to_csv(cr_path, sep="\t", index=False)
                print("[INFO] Wrote {}".format(cr_path))

            # Complete gene x cell-state fold matrix. The detailed table holds only the
            # genes that passed the filters; a viewer that colours a gene across every
            # cell state needs the folds of the states where it was not called.
            fold_matrix = de_store.get("fold_matrix")
            if fold_matrix is not None and not fold_matrix.empty:
                fold_path = os.path.join(deg_dir, "DEG_fold_matrix_{}.tsv".format(tag))
                fold_matrix.to_csv(fold_path, sep="\t")
                print("[INFO] Wrote {} ({} features x {} cell states)".format(
                    fold_path, fold_matrix.shape[0], fold_matrix.shape[1]))
            else:
                print("[WARN] No fold_matrix in de_store; DEG_fold_matrix_{}.tsv not written.".format(tag))

            interaction_root = os.path.join(comparison_root, "interaction-plots")
            if not args.skip_grn and interactions_df is not None:
                detailed = de_store.get("detailed_deg")
                if detailed is None or detailed.empty:
                    if diagnostic_report:
                        print("[DEBUG] No detailed DEG table available for GRN export.")
                else:
                    per_pop_results = {
                        str(pop): grp.copy()
                        for pop, grp in detailed.groupby("population")
                    }

                    if not per_pop_results:
                        if diagnostic_report:
                            print("[DEBUG] No per-population DEG entries found for GRN export.")
                    else:
                        comparison_dir = interaction_root
                        os.makedirs(comparison_dir, exist_ok=True)
                        use_rawp = bool(de_store.get("use_rawp", False))

                        for pop_name, pop_df in per_pop_results.items():
                            if pop_df is None or pop_df.empty:
                                if diagnostic_report:
                                    print(f"[DEBUG] GRN skip {pop_name}: empty per-pop DEG table.")
                                continue

                            stats_df = pop_df.copy()
                            stats_df = stats_df.reset_index(drop=True)
                            stats_df["gene"] = stats_df["gene"].astype(str)
                            stats_df["log2fc"] = pd.to_numeric(stats_df.get("log2fc"), errors="coerce")

                            significance_column = None
                            if use_rawp and "pval" in stats_df.columns and stats_df["pval"].notna().any():
                                significance_column = "pval"
                            elif "fdr" in stats_df.columns:
                                significance_column = "fdr"

                            keep_columns = {"gene", "log2fc", "fdr", "pval"}
                            if significance_column:
                                keep_columns.add(significance_column)
                            keep_columns = [col for col in keep_columns if col in stats_df.columns]

                            selected = (
                                stats_df.loc[:, keep_columns]
                                .dropna(subset=["gene", "log2fc"])
                                .drop_duplicates(subset=["gene"])
                            )

                            if diagnostic_report:
                                print(
                                    f"[DEBUG] GRN candidate genes for {pop_name}: total={len(stats_df)}, "
                                    f"after_cleanup={selected['gene'].nunique()}"
                                )

                            if selected.empty or selected["gene"].nunique() < 2:
                                if diagnostic_report:
                                    print(
                                        f"[DEBUG] GRN skip {pop_name}: insufficient unique genes (n={selected['gene'].nunique()})."
                                    )
                                continue

                            pop_component = NetPerspective.safe_component(pop_name)
                            output_prefix = os.path.join(comparison_dir, pop_component)
                            try:
                                outputs = NetPerspective.generate_network_for_genes(
                                    selected,
                                    interactions_df,
                                    output_prefix,
                                    gene_column="gene",
                                    fold_change_column="log2fc",
                                    pval_column=significance_column if significance_column in selected.columns else None,
                                    max_genes=None,
                                )
                                print(
                                    f"[INFO] Wrote interaction network for {pop_name} ({case_label} vs {control_label}): {outputs[0]}"
                                )
                            except NetPerspective.NetworkGenerationError as ex:
                                if diagnostic_report:
                                    print(f"[DEBUG] Interaction network skipped for {pop_name}: {ex}")
                                else:
                                    print(f"[WARN] No interaction edges found for {pop_name}; skipping network plot.")
                            except ImportError as ex:
                                print(f"[WARN] Interaction plots disabled (missing dependency): {ex}")
                            except Exception as ex:
                                print(f"[WARN] Interaction network failed for {pop_name}: {ex}")

            comp_results.append(
                {
                    "tag": tag,
                    "safe_tag": safe_tag,
                    "case_label": str(case_label),
                    "control_label": str(control_label),
                    "de_store": de_store,
                }
            )

        if args.perturb_screen:
            perturb_root = os.path.join(base_outdir, "Perturb-Comparison")
            perturb_heatmap_dir = os.path.join(perturb_root, "heatmaps")
            os.makedirs(perturb_root, exist_ok=True)
            os.makedirs(perturb_heatmap_dir, exist_ok=True)
            perturb_outputs = build_perturb_screen_heatmaps(
                comp_results=comp_results,
                outdir=perturb_heatmap_dir,
                perturb_target_col=args.perturb_target,
                alpha=float(args.alpha),
                fc_thresh=float(args.fc),
                use_rawp=args.use_rawp,
                goelite_species=args.goelite_species,
                background_genes=background_genes,
                obo_path=args.goelite_obo,
                gaf_path=args.goelite_gaf,
                cache_dir=args.goelite_cache_dir,
                download_dir=goelite_download_dir,
                min_term_size=args.goelite_min_term_size,
                max_term_size=args.goelite_max_term_size,
            )
            print(f"[INFO] Wrote {len(perturb_outputs)} perturbation heatmap set(s) to {perturb_heatmap_dir}")

            combined_out = build_combined_perturb_heatmap(
                comp_results=comp_results,
                outdir=perturb_heatmap_dir,
                perturb_target_col=args.perturb_target,
                alpha=float(args.alpha),
                fc_thresh=float(args.fc),
                use_rawp=args.use_rawp,
                lineage_order=base_pop_order,
                goelite_species=args.goelite_species,
                background_genes=background_genes,
                obo_path=args.goelite_obo,
                gaf_path=args.goelite_gaf,
                cache_dir=args.goelite_cache_dir,
                download_dir=goelite_download_dir,
                min_term_size=args.goelite_min_term_size,
                max_term_size=args.goelite_max_term_size,
            )
            if combined_out:
                print(
                    f"[INFO] Wrote combined perturbation heatmap "
                    f"({combined_out['n_rows']} genes × {combined_out['n_columns']} target×celltype columns): "
                    f"{combined_out['heatmap_pdf']}"
                )

            build_perturb_correlation_heatmap(
                comp_results=comp_results,
                outdir=perturb_heatmap_dir,
                perturb_target_col=args.perturb_target,
                alpha=float(args.alpha),
                fc_thresh=float(args.fc),
                use_rawp=args.use_rawp,
                lineage_order=base_pop_order,
            )

            perturb_cellfreq_dir = os.path.join(perturb_root, "cell-frequency")
            os.makedirs(perturb_cellfreq_dir, exist_ok=True)
            comparison_targets = _unique_preserve_order(
                [str(case_label) for case_label, _ in comps]
                + [str(control_label) for _, control_label in comps]
            )
            _write_perturb_target_frequency_plots(
                source_adata=source_adata,
                population_col=args.population_col,
                perturb_target_col=args.perturb_target,
                targets=comparison_targets,
                outdir=perturb_cellfreq_dir,
                pop_order=base_pop_order,
                comparison_label=f"{args.perturb_target} composition",
                comparison_prefix="Perturb-Comparison",
            )
        elif len(comp_results) > 1:
            multi_root = os.path.join(base_outdir, "Multi-Comparison")
            multi_heatmap_dir = os.path.join(multi_root, "heatmaps")
            multi_deg_dir = os.path.join(multi_root, "DEGs")
            multi_cellfreq_dir = os.path.join(multi_root, "cell-frequency")
            multi_goelite_dir = os.path.join(multi_root, "GeneSetEnrichment")

            os.makedirs(multi_root, exist_ok=True)
            for path in (multi_heatmap_dir, multi_deg_dir, multi_cellfreq_dir):
                os.makedirs(path, exist_ok=True)
            if args.goelite_species:
                os.makedirs(multi_goelite_dir, exist_ok=True)

            all_conditions = []
            for comp in comp_results:
                all_conditions.extend([comp["control_label"], comp["case_label"]])
            all_conditions = _unique_preserve_order(all_conditions)

            _write_cell_frequency_plots(
                adata=adata,
                population_col=args.population_col,
                covariate_col=de_covariate_col,
                conditions=all_conditions,
                outdir=multi_cellfreq_dir,
                comparison_label="Multi-Comparison",
                comparison_prefix="Multi-Comparison",
                pop_order=base_pop_order,
            )

            multi_store = _build_multi_comparison_de_store(
                comp_results=comp_results,
                population_col=args.population_col,
                alpha=float(args.alpha),
                fc_thresh=float(args.fc),
                use_rawp=args.use_rawp,
                base_pop_order=base_pop_order,
            )

            if multi_store is not None:
                multi_goelite_payload = None
                goelite_pattern_path = None
                if args.goelite_species:
                    multi_goelite_payload = run_goelite_for_clusters(
                        de_store=multi_store,
                        background_genes=background_genes,
                        outdir=multi_goelite_dir,
                        comparison_tag="Multi-Comparison",
                        species=args.goelite_species,
                        obo_path=args.goelite_obo,
                        gaf_path=args.goelite_gaf,
                        cache_dir=args.goelite_cache_dir,
                        download_dir=goelite_download_dir,
                        min_term_size=args.goelite_min_term_size,
                        max_term_size=args.goelite_max_term_size,
                    )
                    goelite_pattern_path = os.path.join(
                        multi_goelite_dir, "GOElite_patterns_Multi-Comparison.tsv"
                    )

                heat_png = "heatmap_Multi-Comparison_by_{}.pdf".format(args.population_col)
                heat_tsv = "heatmap_Multi-Comparison_by_{}.tsv".format(args.population_col)
                build_fixed_order_heatmap(
                    multi_store,
                    multi_heatmap_dir,
                    args.population_col,
                    float(args.fc),
                    heatmap_png=heat_png,
                    heatmap_tsv=heat_tsv,
                    goelite_payload=multi_goelite_payload,
                    show_go_terms=bool(multi_goelite_payload),
                    goelite_pattern_path=goelite_pattern_path,
                )

                multi_det = multi_store.get("detailed_deg", pd.DataFrame())
                multi_summ = multi_store.get("summary_per_population", pd.DataFrame())
                multi_assign = multi_store.get("assigned_groups", pd.DataFrame())

                det_path = os.path.join(multi_deg_dir, "DEG_detailed_Multi-Comparison.tsv")
                summ_path = os.path.join(multi_deg_dir, "DEG_summary_Multi-Comparison.tsv")
                assign_path = os.path.join(multi_deg_dir, "DEG_assigned_groups_Multi-Comparison.tsv")

                if not multi_det.empty:
                    multi_det.to_csv(det_path, sep="\t", index=False)
                    print("[INFO] Wrote {}".format(det_path))
                if not multi_summ.empty:
                    multi_summ.to_csv(summ_path, sep="\t", index=False)
                    print("[INFO] Wrote {}".format(summ_path))
                if not multi_assign.empty:
                    multi_assign.to_csv(assign_path, sep="\t", index=False)
                    print("[INFO] Wrote {}".format(assign_path))

        print("[INFO] Completed.")
    finally:
        sys.stdout = stdout_orig
        sys.stderr = stderr_orig
        log_file.close()
        stdout_orig.write(f"[INFO] cellHarmony differential log written to {log_path}\n")
        stdout_orig.flush()


if __name__ == "__main__":
    main()

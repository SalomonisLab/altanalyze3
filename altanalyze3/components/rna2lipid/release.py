"""Fail-closed identity and estimator checks for the promoted lung bundle.

This promotes an already fitted, validated model; it does not fit a candidate
or relax the historical training/source gates in candidate_integrity.py.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.linear_model import ElasticNetCV
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
RELEASE_BUNDLE_PATH = HERE / "rna2lipid_hs_lung_native_log2_20261005_bundle.pkl"
RELEASE_MANIFEST_PATH = HERE / "native_log2_release.json"
MANIFEST_SHA256 = "4d8adc116d7de0e2abbfc10aa2d3ca1d6dac8b8f5efe544bf6af2506b6468dd7"
PREVIOUS_SINGLE_CELL_BUNDLE_PATH = HERE / "rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl"
PREVIOUS_SINGLE_CELL_MANIFEST_PATH = HERE / "CPTT_v1_2_release.json"
PREVIOUS_SINGLE_CELL_MANIFEST_SHA256 = "1e0a43b5c2809d4ed6ce5f4afbe4e010a5d6e9984b70e49f62ce55468c4cb453"
SINGLE_CELL_RELEASE_BUNDLE_PATH = HERE / "rna2lipid_hs_lung_CPM_lipid_share_v1_3_20261203_bundle.pkl"
SINGLE_CELL_MANIFEST_PATH = HERE / "CPM_lipid_share_v1_3_release.json"
SINGLE_CELL_MANIFEST_SHA256 = "00ce8ca8b227927b6806573b4c45446afdea01e3bdd712f137685d2f3c681b7f"


def file_sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def release_manifest():
    if file_sha256(RELEASE_MANIFEST_PATH) != MANIFEST_SHA256:
        raise ValueError("Lipid release manifest changed after review; stop and reconcile it.")
    return json.loads(RELEASE_MANIFEST_PATH.read_text())


def single_cell_release_manifest():
    if file_sha256(SINGLE_CELL_MANIFEST_PATH) != SINGLE_CELL_MANIFEST_SHA256:
        raise ValueError("CPTT single-cell release manifest changed after review.")
    return json.loads(SINGLE_CELL_MANIFEST_PATH.read_text())


def previous_single_cell_release_manifest():
    if file_sha256(PREVIOUS_SINGLE_CELL_MANIFEST_PATH) != PREVIOUS_SINGLE_CELL_MANIFEST_SHA256:
        raise ValueError("The historical CPTT release manifest changed after review.")
    return json.loads(PREVIOUS_SINGLE_CELL_MANIFEST_PATH.read_text())


def exact_identifiers(expected, actual, label):
    if list(actual) != list(expected) or len(set(actual)) != len(actual):
        raise ValueError(f"{label} differs from the complete approved release; do not discard or intersect identities.")


def verify_release_bundle(path, bundle):
    if Path(path).resolve() == RELEASE_BUNDLE_PATH.resolve():
        manifest = release_manifest()
    elif (Path(path).resolve() == SINGLE_CELL_RELEASE_BUNDLE_PATH.resolve()
            or file_sha256(path) == single_cell_release_manifest()['bundle_sha256']):
        manifest = single_cell_release_manifest()
    elif (Path(path).resolve() == PREVIOUS_SINGLE_CELL_BUNDLE_PATH.resolve()
          or file_sha256(path) == previous_single_cell_release_manifest()['bundle_sha256']):
        manifest = previous_single_cell_release_manifest()
    else:
        manifest = release_manifest()
    if file_sha256(path) != manifest["bundle_sha256"]:
        raise ValueError("The default lipid bundle is not the exact validated release.")
    for key, label in [("X_columns", "RNA inputs"), ("Y_columns", "Lipid outputs"),
                       ("training_samples", "Training profiles")]:
        exact_identifiers(manifest[key], bundle[key], label)
    exact_identifiers(manifest["Y_columns"], bundle["models"], "Lipid estimators")
    for key, columns in [("scaler_x", "X_columns"), ("scaler_y", "Y_columns")]:
        scaler = bundle[key]
        if type(scaler) is not StandardScaler or scaler.n_features_in_ != len(manifest[columns]):
            raise ValueError(f"{key} is not the validated StandardScaler.")
        exact_identifiers(manifest[columns], scaler.feature_names_in_, key + " feature order")
        if not np.all(np.asarray(scaler.n_samples_seen_) == 45):
            raise ValueError(f"{key} has an unapproved training roster size.")
        if not all(np.isfinite(getattr(scaler, field)).all() for field in ["mean_", "scale_", "var_"]):
            raise ValueError(f"{key} contains nonfinite values.")
    settings = manifest["method"]["fit_settings"]
    for lipid, entry in bundle["models"].items():
        model = entry["model"]
        if type(model) is not ElasticNetCV:
            raise ValueError(f"{lipid} is not the established ElasticNetCV estimator.")
        genes = entry["genes"]
        if not genes or len(set(genes)) != len(genes) or not set(genes).issubset(manifest["X_columns"]):
            raise ValueError(f"{lipid} has unresolved selected RNA identities.")
        exact_identifiers(genes, model.feature_names_in_, lipid + " selected RNA order")
        expected = {"cv": settings["cv_folds"], "max_iter": settings["max_iter"],
                    "random_state": settings["random_seed"], "n_jobs": settings["n_jobs"],
                    **manifest["method"]["estimator_defaults"], "positive": False}
        for key, value in expected.items():
            if getattr(model, key) != value:
                raise ValueError(f"{lipid}: ElasticNetCV {key} differs from the baseline.")
        np.testing.assert_array_equal(model.alphas, settings["alpha_grid"])
        np.testing.assert_array_equal(model.l1_ratio, settings["l1_ratio_grid"])
        if model.coef_.shape != (len(genes),) or not np.isfinite(model.coef_).all() or not np.isfinite(model.intercept_):
            raise ValueError(f"{lipid}: incomplete/nonfinite fitted coefficients.")
    return manifest

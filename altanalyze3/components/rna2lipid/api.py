from __future__ import annotations

from altanalyze3.components.model_registry import describe_model
from altanalyze3.components.model_registry.registry import sha256_file

from collections import defaultdict
from dataclasses import dataclass
import warnings
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

try:
    from sklearn.exceptions import InconsistentVersionWarning
    from sklearn.utils.validation import check_is_fitted
except ImportError:  # pragma: no cover
    InconsistentVersionWarning = Warning

    def check_is_fitted(estimator, attributes=None) -> None:
        if not hasattr(estimator, "n_features_in_"):
            raise AttributeError("Estimator does not appear to be fitted")

import pickle


# Promoted, complete-panel native-log2 model. The prior bundle stays byte intact.
from .release import (RELEASE_BUNDLE_PATH, SINGLE_CELL_RELEASE_BUNDLE_PATH, PREVIOUS_SINGLE_CELL_BUNDLE_PATH,
                      previous_single_cell_release_manifest, verify_release_bundle,
                      single_cell_release_manifest, release_manifest)

DEFAULT_BUNDLE_PATH = SINGLE_CELL_RELEASE_BUNDLE_PATH
BULK_EVALUATION_BUNDLE_PATH = RELEASE_BUNDLE_PATH
PREVIOUS_BUNDLE_PATH = Path(__file__).with_name("rna2lipid_hs_lung_lipidwise_bundle.pkl")

# Prior lung bundle. Single MultiTaskElasticNetCV over all lipids. Kept for
# provenance and for reproducing results published before 2026-08-30.
LEGACY_MULTITASK_BUNDLE_PATH = Path(__file__).with_name("newnormelastic_multitask_try.pkl")


def _clean_labels(values: Iterable[object]) -> List[str]:
    return [str(value).strip() for value in values]


def _make_unique(values: Sequence[str]) -> List[str]:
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


@dataclass(frozen=True)
class PredictionResult:
    predictions: pd.DataFrame
    summary: Dict[str, object]


def _model_output_scaling_mode(metadata: Optional[Dict[str, object]], scaler_y) -> str:
    scaling_info = (metadata or {}).get("target_scaling")
    if isinstance(scaling_info, dict):
        mode = str(scaling_info.get("mode", "")).strip().lower()
        if mode in {"none", "standard"}:
            return mode
    return "standard" if _transformer_is_fitted(scaler_y) else "none"


def _transformer_is_fitted(transformer) -> bool:
    if transformer is None:
        return False
    fitted_state_attrs = ("scale_", "mean_", "var_", "n_samples_seen_")
    if any(hasattr(transformer, attr) for attr in fitted_state_attrs):
        return True
    try:
        check_is_fitted(transformer, attributes=fitted_state_attrs)
    except Exception:
        return False
    return True



class Rna2LipidBundle:

    def __init__(
        self,
        *,
        bundle_path: Path,
        model=None,
        models=None,
        scaler_x=None,
        scaler_y=None,
        input_genes: Sequence[str],
        output_lipids: Sequence[str],
        metadata: Optional[Dict[str, object]] = None,
    ) -> None:

        self.bundle_path = Path(bundle_path)

        # Old architecture:
        # bundle["model"]
        self.model = model

        # New architecture:
        # bundle["models"][lipid]["model"]
        self.models = models or {}

        self.scaler_x = scaler_x
        self.scaler_y = scaler_y

        self.input_genes = tuple(
            _clean_labels(input_genes)
        )

        self.output_lipids = tuple(
            _clean_labels(output_lipids)
        )

        self.metadata = metadata or {}

        self.target_scaling_mode = (
            _model_output_scaling_mode(
                self.metadata,
                scaler_y,
            )
        )

        self._input_gene_to_index = {
            gene: idx
            for idx, gene
            in enumerate(self.input_genes)
        }

        if self.models:
            self.architecture = "lipidwise"

        elif self.model is not None:
            self.architecture = "single_model"

        else:
            raise ValueError(
                "Bundle contains neither "
                "'model' nor 'models'."
            )


    @classmethod
    def load(
        cls,
        bundle_path: Path | str = DEFAULT_BUNDLE_PATH,
    ) -> "Rna2LipidBundle":

        bundle_path = Path(bundle_path)
        provenance = describe_model("rna2lipid", {"bundle": bundle_path})

        with warnings.catch_warnings():
            warnings.simplefilter(
                "ignore",
                InconsistentVersionWarning,
            )

            with bundle_path.open("rb") as handle:
                bundle = pickle.load(handle)

        if not isinstance(bundle, dict):
            raise TypeError(
                "RNA2Lipid bundle must be a dictionary."
            )

        required = {
            "scaler_x",
            "X_columns",
            "Y_columns",
        }

        missing = required.difference(bundle)

        if missing:
            raise ValueError(
                "Model bundle is missing required keys: "
                f"{sorted(missing)}"
            )

        has_single_model = (
            bundle.get("model") is not None
        )

        has_lipidwise_models = (
            isinstance(
                bundle.get("models"),
                dict,
            )
            and bool(bundle["models"])
        )

        if not has_single_model and not has_lipidwise_models:
            raise ValueError(
                "Model bundle must contain either "
                "'model' for the legacy single-model "
                "architecture or 'models' for the "
                "lipid-wise architecture."
            )

        metadata = dict(
            bundle.get("metadata") or {}
        )

        artifact_sha = provenance['artifacts']['bundle']['sha256']
        single_sha = single_cell_release_manifest()['bundle_sha256']
        bulk_sha = release_manifest()['bundle_sha256']
        previous_single = (bundle_path.resolve() == PREVIOUS_SINGLE_CELL_BUNDLE_PATH.resolve()
                           or artifact_sha == previous_single_cell_release_manifest()['bundle_sha256'])
        if (bundle_path.resolve() in {DEFAULT_BUNDLE_PATH.resolve(), BULK_EVALUATION_BUNDLE_PATH.resolve()}
                or artifact_sha in {single_sha, bulk_sha} or previous_single):
            release = verify_release_bundle(bundle_path, bundle)
            # The source pickle is retained byte-for-byte, including its old
            # candidate labels. Promotion is recorded in the release manifest.
            metadata.update(candidate_only=False, production_default_changed=True,
                            release_id=release["release_id"],
                            bundle_sha256=release["bundle_sha256"],
                            target_scale=release["target_scale"],
                            linear_inverse=release["linear_inverse"],
                            BH_policy=release["BH_policy"])
            is_single_cell = artifact_sha == single_sha or previous_single
            metadata.update(
                model_object_class="lung_single_cell_CPTT" if is_single_cell else "lung_bulk_CPM_evaluation",
                model_version=release.get("model_version", "v1.2" if previous_single else "v1.1"),
                RNA_input_scale=release.get("RNA_input_scale", "log2(CPM + 1)"),
                RNA_normalization_target_sum=release.get("RNA_normalization_target_sum", 10000 if previous_single else 1000000),
                require_complete_RNA_inputs=artifact_sha == single_sha,
                intended_use="single_cell_default" if is_single_cell else "bulk_internal_evaluation_only")

        # Preserve useful metadata from newer bundles.
        for key in (
            "model_name",
            "architecture",
            "model_type",
            "model_architecture",
            "top_gene_options",
            "l1_ratio_grid",
            "alpha_grid",
            "cv_folds",
            "max_iter",
            "sparsity_penalty",
            "random_seed",
            "final_training_seconds",
            "validation_global_metrics",
        ):
            if key in bundle:
                metadata.setdefault(
                    key,
                    bundle[key],
                )

        bundle_cls = {"lung_single_cell_CPTT": LungSingleCellLipidBundle,
                      "lung_bulk_CPM_evaluation": LungBulkEvaluationLipidBundle}.get(
                          metadata.get("model_object_class"), cls)
        bundle = bundle_cls(
            bundle_path=bundle_path,
            model=bundle.get("model"),
            models=bundle.get("models"),
            scaler_x=bundle["scaler_x"],
            scaler_y=bundle.get("scaler_y"),
            input_genes=bundle["X_columns"],
            output_lipids=bundle["Y_columns"],
            metadata=metadata,
        )
        if sha256_file(bundle_path) != provenance["artifacts"]["bundle"]["sha256"]:
            raise RuntimeError("Model artifact changed while loading; retry with immutable files")
        bundle.model_provenance = provenance
        return bundle


    def model_info(self) -> Dict[str, object]:
        info = {
            "bundle_path": str(self.bundle_path),
            **getattr(self, "model_provenance", {}),
            "n_input_genes": len(self.input_genes),
            "n_output_lipids": len(self.output_lipids),
            "architecture": self.architecture,
            "model_class": (
                "lipidwise"
                if self.architecture == "lipidwise"
                else type(self.model).__name__
            ),
            "scaler_x_class": type(self.scaler_x).__name__,
            "scaler_y_class": (
                type(self.scaler_y).__name__
                if self.scaler_y is not None
                else None
            ),
            "target_scaling_mode": self.target_scaling_mode,
        }

        if self.architecture == "lipidwise":
            info["n_lipid_models"] = len(self.models)

        if self.metadata:
            info["metadata"] = self.metadata
        if self.metadata.get('target_scale') == 'native_relative_log2':
            from .output_scale import cptt_metadata
            info['delivered_expression'] = cptt_metadata()
            info['internal_fitted_target_scale'] = 'native_relative_log2'

        return info

        
    def _finish_prediction(self, predicted, summary, output_space):
        """Keep fitted target values internal; declare the delivered lipid space."""
        native = self.metadata.get("target_scale") == "native_relative_log2"
        selected = output_space or ("log2p1" if native else "model")
        summary["model_target_scale"] = self.metadata.get("target_scale", "legacy_log2")
        if selected != "model":
            if not native:
                raise ValueError("The selected bundle's lipid inverse is not declared; do not guess its output transform.")
            from .output_scale import native_to_cptt, cptt_metadata
            values = native_to_cptt(predicted.to_numpy())
            summary.update(cptt_metadata())
            if selected == "log2p1":
                values = np.log1p(values) / np.log(2.)
            elif selected == "linear":
                summary.update(expression_scale="linear", log_pseudocount=0.,
                               abundance_units="lipid CPTT across the complete 202-lipid panel")
            else:
                raise ValueError("Lipid output_space must be 'log2p1', 'linear', or explicit internal 'model'.")
            predicted = pd.DataFrame(values,index=predicted.index,columns=predicted.columns)
            summary["prediction_scale"] = summary["expression_scale"]
        summary["output_space"] = selected
        summary["output_rows"] = len(predicted)
        return PredictionResult(predictions=predicted, summary=summary)

    def _mean_prediction_groups(self, predictions, groups):
        if self.metadata.get("target_scale") != "native_relative_log2":
            return predictions.groupby(groups, dropna=False).mean()
        from .output_scale import native_to_cptt
        cptt = native_to_cptt(predictions.to_numpy())
        rows, names = [], []
        for name, positions in predictions.groupby(groups,dropna=False).indices.items():
            rows.append(np.log2(cptt[positions].mean(axis=0)));names.append(name)
        return pd.DataFrame(rows,index=pd.Index(names,name=groups.name),columns=predictions.columns)

    def predict_from_dataframe(self, expression: pd.DataFrame, *, output_space: Optional[str] = None) -> PredictionResult:
        aligned, matched_genes = self._align_dataframe(expression)
        predicted = self._predict_aligned_matrix(aligned)
        summary = self._build_summary(
            input_rows=int(aligned.shape[0]),
            matched_genes=matched_genes,
            input_kind="dataframe",
        )
        predicted.index = aligned.index
        summary["output_rows"] = int(predicted.shape[0])
        return self._finish_prediction(predicted, summary, output_space)

    def predict_from_h5ad(
        self,
        h5ad_path: Path | str,
        *,
        layer: Optional[str] = None,
        gene_symbol_col: Optional[str] = None,
        groupby: Optional[str] = None,
        chunk_size: int = 2048,
        output_space: Optional[str] = None,
    ) -> PredictionResult:
        h5ad_path = Path(h5ad_path)
        adata = ad.read_h5ad(h5ad_path)

        obs_names = _clean_labels(adata.obs_names)
        if len(set(obs_names)) != len(obs_names):
            obs_names = _make_unique(obs_names)
        adata.obs_names = pd.Index(obs_names)

        if groupby is not None and groupby not in adata.obs.columns:
            raise KeyError(f"Column {groupby!r} was not found in adata.obs")

        gene_labels = self._extract_gene_labels(adata, gene_symbol_col=gene_symbol_col)
        matched_positions = self._matched_model_positions(gene_labels)
        if not matched_positions:
            raise ValueError("No model genes were found in the provided h5ad")
        predictions: List[pd.DataFrame] = []

        for start in range(0, adata.n_obs, chunk_size):
            stop = min(start + chunk_size, adata.n_obs)
            matrix = self._read_matrix_chunk(adata, start=start, stop=stop, layer=layer)
            aligned = self._align_matrix_chunk(matrix, matched_positions)
            predicted = self._predict_aligned_matrix(aligned)
            predicted.index = adata.obs_names[start:stop]
            predictions.append(predicted)

        prediction_df = pd.concat(predictions, axis=0)
        summary = self._build_summary(
            input_rows=int(adata.n_obs),
            matched_genes=len(matched_positions),
            input_kind="h5ad",
        )
        summary["h5ad_path"] = str(h5ad_path)
        summary["layer"] = layer or "X"
        summary["gene_symbol_source"] = gene_symbol_col or "var_names"

        if groupby is not None:
            groups = adata.obs[groupby].astype(str).str.strip()
            prediction_df = self._mean_prediction_groups(prediction_df, groups)
            prediction_df.index.name = groupby
            summary["groupby"] = groupby
            summary["output_rows"] = int(prediction_df.shape[0])
        else:
            summary["output_rows"] = int(prediction_df.shape[0])

        return self._finish_prediction(prediction_df, summary, output_space)

    def predict_from_adata(
        self,
        adata: ad.AnnData,
        *,
        layer: Optional[str] = None,
        gene_symbol_col: Optional[str] = None,
        groupby: Optional[str] = None,
        chunk_size: int = 2048,
        input_log_base: Optional[float] = None,
        input_normalization_target_sum: Optional[float] = None,
        output_space: Optional[str] = None,
    ) -> PredictionResult:
        obs_names = _clean_labels(adata.obs_names)
        if len(set(obs_names)) != len(obs_names):
            obs_names = _make_unique(obs_names)
        prediction_index = pd.Index(obs_names)

        if groupby is not None and groupby not in adata.obs.columns:
            raise KeyError(f"Column {groupby!r} was not found in adata.obs")

        gene_labels = self._extract_gene_labels(adata, gene_symbol_col=gene_symbol_col)
        matched_positions = self._matched_model_positions(gene_labels)
        if not matched_positions:
            raise ValueError("No model genes were found in the provided AnnData")

        predictions: List[pd.DataFrame] = []
        # An explicit caller declaration converts logged RNA to the log2
        # representation used in the validated LungMAP inference. No scale is
        # guessed, and callers supplying the established numeric input retain
        # its exact behavior when this argument is omitted.
        input_scale_factor = 1.0
        if input_log_base is not None:
            if not np.isfinite(input_log_base) or input_log_base <= 0 or np.isclose(input_log_base, 1):
                raise ValueError("RNA log base must be a finite positive number other than 1.")
            input_scale_factor = float(np.log(input_log_base) / np.log(2))
        target_sum = self.metadata.get("RNA_normalization_target_sum")
        total_ratio = 1.0
        if input_normalization_target_sum is not None:
            if target_sum is None or not np.isfinite(input_normalization_target_sum) or input_normalization_target_sum <= 0:
                raise ValueError("A declared RNA normalization total must be finite and positive.")
            total_ratio = target_sum / input_normalization_target_sum
        # Only row labels need cleaning. Copying AnnData also duplicates all RNA,
        # counts, raw and other modalities before otherwise bounded prediction.
        # Read the caller's matrices without modifying its annotations or values.
        for start in range(0, adata.n_obs, chunk_size):
            stop = min(start + chunk_size, adata.n_obs)
            matrix = self._read_matrix_chunk(adata, start=start, stop=stop, layer=layer)
            if input_scale_factor != 1.0:
                matrix = matrix.astype(np.float64) * input_scale_factor
            aligned = self._align_matrix_chunk(matrix, matched_positions, total_ratio=total_ratio)
            predicted = self._predict_aligned_matrix(aligned)
            predicted.index = prediction_index[start:stop]
            predictions.append(predicted)

        prediction_df = pd.concat(predictions, axis=0)
        summary = self._build_summary(
            input_rows=int(adata.n_obs),
            matched_genes=len(matched_positions),
            input_kind="adata",
        )
        summary["layer"] = layer or "X"
        summary["gene_symbol_source"] = gene_symbol_col or "var_names"

        if input_log_base is not None:
            summary["RNA_input_log_base"] = float(input_log_base)
            summary["RNA_model_log_base"] = 2.0
            summary["RNA_log_base_conversion_factor"] = input_scale_factor
        if input_normalization_target_sum is not None:
            summary["source_RNA_normalization_total"] = float(input_normalization_target_sum)
            summary["model_RNA_normalization_total"] = float(target_sum)

        if groupby is not None:
            groups = adata.obs[groupby].astype(str).str.strip().copy()
            groups.index = prediction_index
            prediction_df = self._mean_prediction_groups(prediction_df, groups)
            prediction_df.index.name = groupby
            summary["groupby"] = groupby

        summary["output_rows"] = int(prediction_df.shape[0])
        return self._finish_prediction(prediction_df, summary, output_space)

    def _align_dataframe(self, expression: pd.DataFrame) -> Tuple[pd.DataFrame, int]:
        if expression.empty:
            raise ValueError("Expression dataframe is empty")

        df = expression.copy()
        df.index = _clean_labels(df.index)
        df.columns = _clean_labels(df.columns)
        df = df.T.groupby(level=0).mean().T
        df = df.apply(pd.to_numeric, errors="coerce")
        if self.metadata.get("require_complete_RNA_inputs"):
            self._check_required_inputs(df.columns)
            if not np.isfinite(df.loc[:, self.input_genes].to_numpy()).all():
                raise ValueError("Required RNA expression has nonfinite values.")
        else:
            df = df.fillna(0.0)

        matched_genes = int(df.columns.isin(self.input_genes).sum())
        if matched_genes == 0:
            raise ValueError("No model genes were found in the provided dataframe")
        aligned = df.reindex(columns=self.input_genes, fill_value=0.0)
        return aligned, matched_genes

    def _extract_gene_labels(self, adata: ad.AnnData, *, gene_symbol_col: Optional[str]) -> List[str]:
        if gene_symbol_col is None:
            return _clean_labels(adata.var_names)
        if gene_symbol_col not in adata.var.columns:
            raise KeyError(f"Column {gene_symbol_col!r} was not found in adata.var")
        return _clean_labels(adata.var[gene_symbol_col].tolist())

    def _check_required_inputs(self, gene_labels: Sequence[str]) -> None:
        if self.metadata.get("require_complete_RNA_inputs"):
            present = set(gene_labels)
            missing = [gene for gene in self.input_genes if gene not in present]
            if missing:
                raise ValueError(f"{len(missing)} required RNA genes are unresolved: " + ", ".join(missing[:12]))

    def _matched_model_positions(self, gene_labels: Sequence[str]) -> List[Tuple[int, List[int]]]:
        self._check_required_inputs(gene_labels)
        positions_by_gene: Dict[str, List[int]] = defaultdict(list)
        for idx, gene in enumerate(gene_labels):
            if gene:
                positions_by_gene[gene].append(idx)

        matched: List[Tuple[int, List[int]]] = []
        for gene, source_positions in positions_by_gene.items():
            model_idx = self._input_gene_to_index.get(gene)
            if model_idx is not None:
                matched.append((model_idx, source_positions))
        return matched

    def _read_matrix_chunk(
        self,
        adata: ad.AnnData,
        *,
        start: int,
        stop: int,
        layer: Optional[str],
    ):
        if layer is None:
            return adata.X[start:stop]
        if layer not in adata.layers:
            raise KeyError(f"Layer {layer!r} was not found in adata.layers")
        return adata.layers[layer][start:stop]

    def _align_matrix_chunk(
        self,
        matrix,
        matched_positions: Sequence[Tuple[int, Sequence[int]]],
        *,
        total_ratio: float = 1.0,
    ) -> np.ndarray:
        n_rows = matrix.shape[0]
        aligned = np.zeros((n_rows, len(self.input_genes)), dtype=float)

        # Slice the batch once. Repeated CSR column slicing scanned every stored
        # entry once per model gene (over 1,300 scans for the lung model).
        # Preserve source order and the original float64 duplicate-gene mean.
        columns = [pos for _, positions in matched_positions for pos in positions]
        selected = matrix[:, columns]
        selected = selected.toarray() if sparse.issparse(selected) else np.asarray(selected)
        if self.metadata.get("require_complete_RNA_inputs") and not np.isfinite(selected).all():
            raise ValueError("Required RNA expression has nonfinite values.")
        if total_ratio != 1.0:
            # Rescale linear RNA before taking log2. Apply to source columns
            # before combining duplicate symbols.
            values = np.asarray(selected, dtype=np.float64)
            selected = np.log1p(np.expm1(values * np.log(2.0)) * total_ratio) / np.log(2.0)
        offset = 0
        for model_idx, source_positions in matched_positions:
            width = len(source_positions)
            chunk = selected[:, offset:offset + width]
            aligned[:, model_idx] = np.asarray(chunk, dtype=float).mean(axis=1)
            offset += width

        return aligned

    def _predict_aligned_matrix(
        self,
        aligned_matrix,
    ) -> pd.DataFrame:

        if not isinstance(
            aligned_matrix,
            pd.DataFrame,
        ):
            aligned_matrix = pd.DataFrame(
                aligned_matrix,
                columns=self.input_genes,
            )

        # Scale complete RNA matrix using the training scaler.
        transformed = self.scaler_x.transform(
            aligned_matrix
        )

        transformed_df = pd.DataFrame(
            np.asarray(
                transformed,
                dtype=float,
            ),
            index=aligned_matrix.index,
            columns=self.input_genes,
        )

        # Evaluate the deployed linear regressors together, using their stored
        # coefficients, intercepts and selected-gene order. No model is fitted
        # or replaced. Unsupported estimators retain their predict() path.
        linear_parameters = (self._lipidwise_linear_parameters()
                             if self.architecture == "lipidwise" and np.isfinite(transformed).all() else None)
        if linear_parameters is not None:
            weights, intercepts = linear_parameters
            predicted = np.asarray(transformed, dtype=float) @ weights + intercepts

        elif self.architecture == "lipidwise":

            if not self.models:
                raise ValueError(
                    "Architecture is 'lipidwise' but "
                    "self.models is empty."
                )

            prediction_columns = {}

            for lipid in self.output_lipids:

                if lipid not in self.models:
                    raise ValueError(
                        f"No model entry exists for lipid {lipid!r}"
                    )

                model_info = self.models[lipid]

                if not isinstance(model_info, dict):
                    raise TypeError(
                        f"Model entry for {lipid!r} is "
                        f"{type(model_info).__name__}; expected dict."
                    )

                estimator = model_info.get("model")

                if estimator is None:
                    raise ValueError(
                        f"The stored model for lipid {lipid!r} is None."
                    )

                if not hasattr(estimator, "predict"):
                    raise TypeError(
                        f"The stored model for lipid {lipid!r} "
                        f"is {type(estimator).__name__} and does "
                        "not have predict()."
                    )

                selected_genes = model_info.get(
                    "genes"
                )

                if not selected_genes:
                    raise ValueError(
                        f"No selected genes were stored for "
                        f"lipid {lipid!r}."
                    )

                selected_genes = [
                    str(gene).strip()
                    for gene in selected_genes
                ]

                missing = [
                    gene
                    for gene in selected_genes
                    if gene not in transformed_df.columns
                ]

                if missing:
                    raise ValueError(
                        f"Model for lipid {lipid!r} contains "
                        f"{len(missing)} genes that are not in "
                        f"X_columns. First missing genes: "
                        f"{missing[:10]}"
                    )

                lipid_frame = transformed_df.loc[:, selected_genes]
                lipid_matrix = (
                    lipid_frame if hasattr(estimator, "feature_names_in_")
                    else lipid_frame.to_numpy(dtype=float)
                )

                expected_features = getattr(
                    estimator,
                    "n_features_in_",
                    None,
                )

                if expected_features is not None:

                    if (
                        int(expected_features)
                        != lipid_matrix.shape[1]
                    ):
                        raise ValueError(
                            f"Lipid {lipid!r}: estimator expects "
                            f"{int(expected_features)} genes but "
                            f"{lipid_matrix.shape[1]} were supplied."
                        )

                try:

                    lipid_prediction = estimator.predict(
                        lipid_matrix
                    )

                except Exception as exc:

                    raise RuntimeError(
                        f"Prediction failed specifically for "
                        f"lipid {lipid!r} using model "
                        f"{type(estimator).__name__}: {exc}"
                    ) from exc

                prediction_columns[lipid] = (
                    np.asarray(
                        lipid_prediction,
                        dtype=float,
                    )
                    .reshape(-1)
                )

            predicted = (
                pd.DataFrame(
                    prediction_columns,
                    index=aligned_matrix.index,
                )
                .reindex(
                    columns=self.output_lipids
                )
                .to_numpy(dtype=float)
            )

        # old SINGLE-MODEL ARCHITECTURE
        elif self.architecture == "single_model":

            if self.model is None:
                raise ValueError(
                    "Architecture is 'single_model' but "
                    "self.model is None. This bundle may actually "
                    "be a lipid-wise bundle."
                )

            if not hasattr(
                self.model,
                "predict",
            ):
                raise TypeError(
                    "Legacy model does not have predict()."
                )

            model_input = (
                pd.DataFrame(transformed, index=aligned_matrix.index, columns=self.input_genes)
                if hasattr(self.model, "feature_names_in_") else transformed
            )
            predicted = self.model.predict(model_input)

            predicted = np.asarray(
                predicted,
                dtype=float,
            )

            if predicted.ndim == 1:
                predicted = predicted.reshape(
                    -1,
                    1,
                )

        else:

            raise ValueError(
                f"Unknown RNA2Lipid architecture: "
                f"{self.architecture!r}"
            )

        if predicted.shape[1] != len(
            self.output_lipids
        ):
            raise ValueError(
                f"Prediction returned "
                f"{predicted.shape[1]} lipid columns, "
                f"but the bundle declares "
                f"{len(self.output_lipids)}."
            )
        if self.target_scaling_mode == "standard":

            if (
                self.scaler_y is None
                or not _transformer_is_fitted(
                    self.scaler_y
                )
            ):
                raise ValueError(
                    "Predictions were trained on standardized "
                    "lipid targets, but scaler_y is missing "
                    "or unfitted."
                )

            predicted = (
                self.scaler_y
                .inverse_transform(
                    predicted
                )
            )

        else:

            predicted = np.asarray(
                predicted,
                dtype=float,
            )

        return pd.DataFrame(
            predicted,
            index=aligned_matrix.index,
            columns=self.output_lipids,
        )


    def _lipidwise_linear_parameters(self):
        """Pack supported stored predictors; malformed/other models use the original path.

        Rebuild per batch so a caller updating a stored estimator cannot receive
        stale coefficients. Both RNA and target scalers remain in the caller.
        """
        from sklearn.linear_model import ElasticNet, ElasticNetCV

        if (len(set(self.input_genes)) != len(self.input_genes)
                or len(set(self.output_lipids)) != len(self.output_lipids)):
            return None
        weights = np.zeros((len(self.input_genes), len(self.output_lipids)), dtype=float)
        intercepts = np.empty(len(self.output_lipids), dtype=float)
        for column, lipid in enumerate(self.output_lipids):
            entry = self.models.get(lipid)
            if not isinstance(entry, dict):
                return None
            estimator = entry.get("model")
            # Exact classes: custom subclasses may implement different predict().
            if type(estimator) not in (ElasticNet, ElasticNetCV):
                return None
            genes = entry.get("genes")
            if not genes:
                return None
            genes = [str(gene).strip() for gene in genes]
            if any(gene not in self._input_gene_to_index for gene in genes):
                return None
            if getattr(estimator, "n_features_in_", None) != len(genes):
                return None
            if hasattr(estimator, "feature_names_in_") and not np.array_equal(estimator.feature_names_in_, genes):
                return None
            coefficient = np.asarray(getattr(estimator, "coef_", None), dtype=float)
            intercept = np.asarray(getattr(estimator, "intercept_", None), dtype=float)
            if coefficient.shape != (len(genes),) or intercept.ndim != 0:
                return None
            if not np.isfinite(coefficient).all() or not np.isfinite(intercept):
                return None
            positions = [self._input_gene_to_index[gene] for gene in genes]
            np.add.at(weights[:, column], positions, coefficient)
            intercepts[column] = float(intercept)
        return weights, intercepts


    def _build_summary(self, *, input_rows: int, matched_genes: int, input_kind: str) -> Dict[str, object]:
        return {
            "bundle_path": str(self.bundle_path),
            **getattr(self, "model_provenance", {}),
            "input_kind": input_kind,
            "input_rows": input_rows,
            "matched_genes": matched_genes,
            "missing_genes": len(self.input_genes) - matched_genes,
            "model_gene_count": len(self.input_genes),
            "output_lipid_count": len(self.output_lipids),
            "target_scaling_mode": self.target_scaling_mode,
            "architecture": self.architecture,
            "prediction_scale": self.metadata.get("target_scale", "legacy_log2"),
            "release_id": self.metadata.get("release_id", "explicit_bundle_override"),
            "model_object_class": self.metadata.get("model_object_class", "historical_explicit_override"),
            "RNA_input_scale": self.metadata.get("RNA_input_scale", "unspecified_historical_input"),
            "model_version": self.metadata.get("model_version", "historical"),
        }


def load_bundle(bundle_path: Path | str = DEFAULT_BUNDLE_PATH) -> Rna2LipidBundle:
    return Rna2LipidBundle.load(bundle_path=bundle_path)


class LungSingleCellLipidBundle(Rna2LipidBundle):
    """CPM-trained lung model with lipid-share output for scALABLE."""


class LungBulkEvaluationLipidBundle(Rna2LipidBundle):
    """CPM-trained lung model, explicitly restricted to internal bulk evaluations."""


def load_bulk_evaluation_bundle() -> LungBulkEvaluationLipidBundle:
    return Rna2LipidBundle.load(BULK_EVALUATION_BUNDLE_PATH)

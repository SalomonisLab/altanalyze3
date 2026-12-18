import os, time, sys, shutil, re
import tempfile
from pathlib import Path
from datetime import datetime
import pandas as pd
import numpy as np
import scipy.sparse as sp
from scipy.sparse import issparse
import scanpy as sc
import anndata as ad
from glob import glob
from tqdm import tqdm
from scipy.spatial.distance import cdist
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import warnings
warnings.filterwarnings("ignore", message="Variable names are not unique. To make them unique, call `.var_names_make_unique`.")
warnings.filterwarnings("ignore", category=pd.errors.PerformanceWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning, message=".*invalid value encountered in log2.*")
warnings.filterwarnings("ignore", category=FutureWarning, message=".*default backend for leiden will be igraph.*")
warnings.filterwarnings("ignore", category=UserWarning, message="Received a view of an AnnData. Making a copy.")

plt.rcParams['axes.linewidth'] = 0.5
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['DejaVu Sans']
plt.rcParams['figure.facecolor'] = 'white'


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


def assess_expression_scale(adata, *, random_state=0):
    """Classify what adata.X and layers['counts'] hold, and decide what to skip.

    Uses the same classifier ICGS3 uses, so both programs read a matrix the same way:
      counts              integers -> QC thresholds and log normalization both apply
      log                 already depth-normalized and log-transformed -> do neither again
      linear_non_integer  model output such as TotalVI -> do not treat as sequencing depth
      centered            z-scored or residualised -> unusable for count-based steps

    Returns a decision dict. Never raises; the caller decides what to do.
    """
    from altanalyze3.components.clustering.ICGS import infer_expression_scale

    # A verdict stored in uns describes X as it was when that verdict was made, not as it
    # is now. combined_with_umap_and_markers.h5ad carries x_verdict "counts" and
    # skip_normalization False, yet its X holds log1p CP10k values and uns['log1p'] exists:
    # the run that wrote it classified raw counts, normalized X, then saved both. Every later
    # read trusted the stale verdict and log-transformed an already log-transformed matrix.
    # So the classifier always runs now, and a stored verdict is reported, never obeyed.
    stored = getattr(adata, "uns", {}).get("cellharmony_expression_scale")

    workspace = getattr(adata, '_matrix_workspace', None)
    probe = workspace.scale_probe(adata, random_state) if workspace is not None else adata
    reports = {"X": infer_expression_scale(probe.X, name="X", random_state=random_state)}
    if "counts" in getattr(adata, "layers", {}):
        reports["counts"] = infer_expression_scale(
            probe.layers["counts"], name="layers['counts']", random_state=random_state
        )
    for r in reports.values():
        if r["verdict"] == "empty":
            print(f"[scale] {r['name']} holds no nonzero values")
            continue
        print(f"[scale] {r['name']} looks like {r['verdict'].upper()} -- {r['reason']} "
              f"(min {r['min']:.4g}, 99th pct {r['q99']:.4g}, max {r['max']:.4g}, "
              f"{100 * r['frac_integer']:.1f}% integer)")

    x_verdict = reports["X"]["verdict"]
    counts_verdict = reports.get("counts", {}).get("verdict")
    already_scaled = x_verdict == "log"
    decision = {
        "reports": reports,
        "x_verdict": x_verdict,
        "counts_verdict": counts_verdict,
        "skip_normalization": already_scaled or x_verdict in ("linear_non_integer", "centered"),
        "skip_qc": already_scaled,
    }
    if already_scaled:
        print("[scale] X is already depth-normalized and log-transformed. Skipping QC filtering, "
              "scaling and log normalization; cellHarmony will work with the matrix as it stands.")
        if counts_verdict == "counts":
            print("[scale] NOTE layers['counts'] holds real counts, so count-based QC remains "
                  "possible. It is skipped because the input is already scaled.")
    elif x_verdict == "linear_non_integer":
        print("[scale] X holds linear non-integer values, for example TotalVI denoised "
              "expression. Skipping normalization, because per-cell depth is already removed. "
              "QC thresholds still run and should be read as approximate.")
    elif x_verdict == "centered":
        print("[scale] WARNING X looks z-scored or residualised. Skipping normalization. "
              "Count-based QC on this matrix is meaningless.")
    if stored is not None:
        stored_verdict = stored.get("x_verdict") if hasattr(stored, "get") else None
        if stored_verdict != x_verdict:
            print("[scale] NOTE this object stores an older verdict of %r for X. The matrix "
                  "in hand is %r. The stored verdict is ignored." % (stored_verdict, x_verdict))
    # The decision is deliberately NOT written back into adata.uns. Writing it produced the
    # stale verdict described above once the caller normalized X and saved the object.
    return decision


def normalize_adata(adata, show_progress=False):
    """Log-normalize the AnnData object in-place."""
    def normalize_total():
        matrix = adata.X
        workspace = getattr(adata, '_matrix_workspace', None)
        if workspace is not None and matrix.dtype.kind != 'f':
            adata.X = matrix = workspace.copy_matrix(matrix, dtype=np.float32)
        if not sp.isspmatrix_csr(matrix) or adata.is_view or matrix.dtype.kind != 'f':
            sc.pp.normalize_total(adata, target_sum=1e4)
            return
        # Scanpy expands each row's divisor to every stored count and creates
        # a second full data buffer. Keep identical division arithmetic, but
        # bound those temporaries to at most ~4M entries (one row minimum).
        divisors = np.asarray(matrix.sum(axis=1)).ravel() / 1e4
        if np.any(divisors == 0):
            import warnings
            warnings.warn("Some cells have zero counts", UserWarning, stacklevel=2)
        divisors = divisors.copy() + (divisors == 0)
        start = 0
        while start < matrix.shape[0]:
            end = min(matrix.shape[0], max(start + 1, int(np.searchsorted(
                matrix.indptr, int(matrix.indptr[start]) + 4_000_000, side='right') - 1)))
            lo, hi = int(matrix.indptr[start]), int(matrix.indptr[end])
            factors = np.repeat(divisors[start:end], np.diff(matrix.indptr[start:end + 1]))
            np.divide(matrix.data[lo:hi], factors, out=matrix.data[lo:hi])
            if workspace is not None and start % 16384 < end - start:
                workspace.release_pages()
            start = end
    def log_transform():
        workspace = getattr(adata, '_matrix_workspace', None)
        if workspace is None:
            sc.pp.log1p(adata)
            return
        matrix = adata.X
        values = matrix.data if sp.issparse(matrix) else matrix.reshape(-1)
        for start in range(0, values.size, 4_000_000):
            np.log1p(values[start:start + 4_000_000], out=values[start:start + 4_000_000])
            if start % 32_000_000 == 0:
                workspace.release_pages()
        adata.uns['log1p'] = {'base': None}
        workspace.release_pages()
    if show_progress:
        with tqdm(total=2, desc="Normalization steps") as pbar:
            normalize_total(); pbar.update(1)
            log_transform(); pbar.update(1)
    else:
        normalize_total()
        log_transform()
    adata.uns["RNA_normalization_target_sum"] = 10000.0

def save_marker_genes(adata, groupby, output_file):
    deg = pd.DataFrame(adata.uns['rank_genes_groups']['names'])
    deg.to_csv(output_file, sep='\t', index=False)


def write_umap_coordinates(adata, ref_name, output_dir, coords=None, source="computed"):
    """Write barcode, UMAP-X, UMAP-Y and the reference state to umap_coordinates.txt.

    A UMAP that lives only inside an h5ad cannot be redrawn or joined to the assignment
    table without reopening a multi-gigabyte file, so every path that computes or inherits
    coordinates writes the same text table through this function.

    Pass coords to write a freshly computed embedding. Leave coords as None to export what
    the object already carries. Returns the path, or None when no coordinates exist.
    """
    if coords is None:
        if "X_umap" in getattr(adata, "obsm", {}):
            coords = adata.obsm["X_umap"]
            source = source if source != "computed" else "existing obsm['X_umap']"
        elif {"UMAP-X", "UMAP-Y"}.issubset(set(adata.obs.columns)):
            coords = adata.obs[["UMAP-X", "UMAP-Y"]].to_numpy()
            source = source if source != "computed" else "existing obs['UMAP-X'/'UMAP-Y']"
        else:
            print("[umap] the object carries no obsm['X_umap'] and no obs['UMAP-X'/'UMAP-Y']. "
                  "No coordinates exported. Add --generate_umap to compute them.")
            return None
    coords = np.asarray(coords)
    if coords.ndim != 2 or coords.shape[1] < 2:
        raise ValueError("UMAP coordinates have shape %s; two columns are required"
                         % (coords.shape,))
    if coords.shape[0] != adata.n_obs:
        raise ValueError("UMAP coordinates hold %d rows and the object holds %d cells"
                         % (coords.shape[0], adata.n_obs))
    table = {
        "barcode": adata.obs_names.astype(str),
        "UMAP-X": coords[:, 0],
        "UMAP-Y": coords[:, 1],
    }
    if ref_name in adata.obs.columns:
        table[ref_name] = adata.obs[ref_name].astype(str).values
    path = os.path.join(output_dir, "umap_coordinates.txt")
    pd.DataFrame(table).to_csv(path, sep="\t", index=False)
    print("[umap] wrote %d %s coordinates -> %s" % (coords.shape[0], source, path))
    return path


def ensure_category_palette(adata, column):
    if column not in adata.obs:
        return
    obs_col = adata.obs[column].astype(str)
    adata.obs[column] = pd.Categorical(obs_col)
    categories = adata.obs[column].cat.categories
    num_cats = len(categories)
    base_palette = list(sc.pl.palettes.default_102)
    if num_cats <= len(base_palette):
        palette = base_palette[:num_cats]
    else:
        cmap = plt.get_cmap("gist_ncar", num_cats)
        palette = [mcolors.to_hex(cmap(i)) for i in range(num_cats)]
    adata.uns[f"{column}_colors"] = palette

def attach_secondary_feature_ids(adata, source_path):
    """Retain the Ensembl ID alongside the gene symbol for provenance.

    SoupX writes its matrix through DropletUtils::write10xCounts, whose genes.tsv is
    symbol/symbol, so the Ensembl column is gone before scanpy sees it and var['gene_ids']
    ends up holding the symbol. The Cell Ranger features.tsv that DOES carry Ensembl IDs sits
    beside it and is row-for-row identical (R make.unique() on its symbols reproduces the
    soupX names exactly), so the ID is recoverable by row position.

    Sets adata.var['ensembl_id'] when a sibling features file with real Ensembl IDs and a
    matching row count is found. Leaves the object untouched otherwise. Never drops features.
    """
    import gzip as _gzip
    n = adata.n_vars
    base = source_path if os.path.isdir(source_path) else os.path.dirname(source_path)
    cands = []
    for d in (base, os.path.join(base, os.pardir, "filtered_feature_bc_matrix"),
              os.path.join(base, os.pardir, "raw_feature_bc_matrix")):
        for fn in ("features.tsv.gz", "features.tsv", "genes.tsv.gz", "genes.tsv"):
            cands.append(os.path.normpath(os.path.join(d, fn)))
    for c in cands:
        if not os.path.exists(c):
            continue
        try:
            op = _gzip.open(c, "rt") if c.endswith(".gz") else open(c)
            with op as fh:
                rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
        except Exception:
            continue
        if len(rows) != n or not rows or len(rows[0]) < 2:
            continue
        ids = [r[0] for r in rows]
        if sum(1 for x in ids[:200] if x.startswith("ENS")) < 100:
            continue                      # symbol/symbol file: carries no secondary ID
        adata.var["ensembl_id"] = ids
        adata.uns["secondary_feature_id_source"] = c
        print("[features] retained Ensembl IDs for %d features from %s" % (n, c))
        return True
    return False

def combine_and_align_h5(
    h5_files, 
    cellharmony_ref,
    h5ad_file=None,
    output_dir="output",
    export_cptt=False,
    export_h5ad=False,
    min_genes=500,
    min_cells=None,   # never exclude features (user directive 2026-08-27)
    min_counts=1000,
    mit_percent=10,
    generate_umap=False,
    umap_features="markers",
    umap_init="spectral",
    export_umap=False,
    save_adata=False,
    unsupervised_cluster=False,
    leiden_resolution=0.5,
    append_obs_field=None,
    alignment_mode="cosine",
    min_alignment_score=None,
    gene_translation_file=None,
    metacell_align=False,
    metacell_target_size=50,
    metacell_min_size=25,
    metacell_max_size=100,
    metacell_algorithm="kmeans",
    metacell_neighbors=30,
    metacell_hvg=3000,
    metacell_pcs=50,
    metacell_random_count=50,
    metacell_random_cells=5,
    metacell_random_replacement=False,
    metacell_random_state=0,
    ambient_correct_cutoff=None,
    concat_on_disk=False,
    concat_batch_size=50,
    verbose_import=False,
    return_adata=False,
    reference_genes_only=False,
    adata=None,
    ambient_memory_efficient=False,
    stream_10x_inputs=False,
    unaligned_h5ad=None,
    bounded_h5ad=False,
    qc_normalized_input=False,
    existing_counts_source=None,
):
    """``adata`` is an in-memory cells x genes AnnData, for example one read by
    ``sparse_stream.read_sparse_stream``. It takes the same path as ``h5ad_file``: gene
    translation, unique names, ambient correction, then QC. Pass one of the two, not both.
    ``ambient_memory_efficient`` omits the duplicate soupx_corrected layer; corrected
    counts are retained in X and subsequently in layers['counts']."""
    start_time = time.time()
    output_dir = os.path.abspath(output_dir)
    os.makedirs(output_dir, exist_ok=True)

    def _rss_mb():
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        if sys.platform == "darwin":
            return rss / (1024 * 1024)
        return rss / 1024.0

    def _log_step(message, elapsed=None):
        timing = f" time={elapsed:.2f}s" if elapsed is not None else ""
        print(f"[mem][timing] {message}{timing} rss={_rss_mb():.1f}MB")

    def _qc_matrix(adata):
        if "counts" in adata.layers:
            return adata.layers["counts"], "layers['counts']"
        return adata.X, "X"

    def _filter_cells_min_genes(adata, min_genes, matrix):
        if min_genes is None:
            return
        X = matrix
        if sp.issparse(X):
            X = X.tocsr()
            n_genes = np.diff(X.indptr)
        else:
            n_genes = np.sum(X > 0, axis=1)
        keep = np.asarray(n_genes).ravel() >= min_genes
        if keep.all():
            return                        # a subset that keeps every cell still copies X
        adata._inplace_subset_obs(keep)

    def _filter_genes_min_cells(adata, min_cells, matrix):
        if min_cells is None:
            return
        X = matrix
        if sp.issparse(X):
            X = X.tocsr()
            n_cells = np.bincount(X.indices, minlength=X.shape[1])
        else:
            n_cells = np.sum(X > 0, axis=0)
        keep = np.asarray(n_cells).ravel() >= min_cells
        if keep.all():
            return                        # a subset that keeps every gene still copies X
        adata._inplace_subset_var(keep)

    def _filter_cells_min_counts(adata, min_counts, matrix):
        if min_counts is None:
            return
        X = matrix
        if sp.issparse(X):
            X = X.tocsr()
            counts = np.asarray(X.sum(axis=1)).ravel()
        else:
            counts = np.sum(X, axis=1)
        keep = np.asarray(counts).ravel() >= min_counts
        if keep.all():
            return                        # a subset that keeps every cell still copies X
        adata._inplace_subset_obs(keep)

    def _apply_qc_filters(adata):
        workspace = getattr(adata, '_matrix_workspace', None)
        if workspace is not None:
            if qc_normalized_input:
                from .existing_inputs import mitochondrial_mask
                mito = mitochondrial_mask(adata.var)
                if mit_percent is not None and not mito.any():
                    print('[qc] Mitochondrial filtering unavailable: mitochondrial genes are absent from the supplied gene panel.')
                return workspace.qc(adata, min_genes, min_cells, min_counts,
                                    mit_percent if mito.any() else None, mitochondrial_genes=mito)
            return workspace.qc(adata, min_genes, min_cells, min_counts, mit_percent)
        matrix, source = _qc_matrix(adata)
        if source != "X":
            print(f"[qc] Using {source} for QC filters")
        _filter_cells_min_genes(adata, min_genes, matrix)
        print(f"Cells remaining after min_genes {min_genes} filtering: {adata.n_obs}")
        matrix, _ = _qc_matrix(adata)
        _filter_genes_min_cells(adata, min_cells, matrix)
        matrix, _ = _qc_matrix(adata)
        _filter_cells_min_counts(adata, min_counts, matrix)
        print(f"Cells remaining after min_counts {min_counts} filtering: {adata.n_obs}")
        if mit_percent is None:
            return adata
        matrix, _ = _qc_matrix(adata)
        mito_genes = adata.var_names.str.upper().str.startswith("MT-")
        if qc_normalized_input:
            from .existing_inputs import mitochondrial_mask
            mito_genes = mitochondrial_mask(adata.var)
            if not mito_genes.any():
                print('[qc] Mitochondrial filtering unavailable: mitochondrial genes are absent from the supplied gene panel.')
                return adata
        mito_counts = np.asarray(matrix[:, mito_genes].sum(axis=1)).ravel()
        total_counts = np.asarray(matrix.sum(axis=1)).ravel()
        total_counts = np.maximum(total_counts, 1e-12)
        adata.obs["pct_counts_mt"] = (mito_counts / total_counts) * 100
        keep_mt = (adata.obs["pct_counts_mt"] < mit_percent).to_numpy()
        if keep_mt.all():
            # Copying a 1.68M cell object to exclude nothing cost 138 GB and killed job
            # 1203663 with TERM_MEMLIMIT. The column is still written, so nothing is lost.
            print(f"Cells remaining after mito-percent filtering: {adata.n_obs} "
                  f"(no cell excluded at mit_percent {mit_percent}; object not copied)")
            return adata
        adata = adata[keep_mt].copy()
        print(f"Cells remaining after mito-percent filtering: {adata.n_obs}")
        return adata
    # cellharmony_ref=None is QC-only mode: load, ambient-correct, QC and normalize, then
    # return before alignment. scALABLE-discover uses it so its QC is this exact code.
    qc_only = cellharmony_ref is None
    if qc_only and (metacell_align or reference_genes_only or unsupervised_cluster
                    or generate_umap or export_cptt):
        raise ValueError("cellharmony_ref=None runs QC only; metacell_align, reference_genes_only, "
                         "unsupervised_cluster, generate_umap and export_cptt need a reference.")
    if qc_only:
        reference_df = cell_populations = ref_name = None
    else:
        reference_df = pd.read_csv(cellharmony_ref, sep='\t', index_col=0)
        cell_populations = reference_df.columns.tolist()
        ref_name = os.path.basename(cellharmony_ref)[:-4]

    # Optional gene translation table (e.g., Ensembl → Symbol)
    translation_map = None
    if gene_translation_file is not None and os.path.exists(gene_translation_file):
        translation_map = load_gene_translation(gene_translation_file)


    def _apply_ambient_correction(adata_combined):
        """Run ambient RNA correction when the caller asked for it.

        This body used to sit inline inside the multi-h5 input branch only, so
        --ambient_correct_cutoff was accepted and then silently ignored for --h5ad input.
        A run looked normal and produced uncorrected counts. Both input paths now call this.
        """
        if ambient_correct_cutoff is None:
            return adata_combined
        ambient_dir = os.path.join(output_dir, "ambient")
        os.makedirs(ambient_dir, exist_ok=True)
        try:
            from altanalyze3.components.ambient_rna import ambient_subtract
        except ImportError as exc:
            raise RuntimeError(
                "Ambient RNA correction requested (--ambient_correct_cutoff) but the "
                "ambient_subtract module is unavailable."
            ) from exc

        library_col = next((key for key in ("scalable_upload", "Library", "sample")
                            if key in adata_combined.obs.columns), None)
        if library_col is None:
            adata_combined.obs["Library"] = "Library_1"
            library_col = "Library"

        ambient_rho = str(ambient_correct_cutoff).strip()
        print(f"[INFO] Running ambient RNA correction (rho={ambient_rho})...")
        # Ambient subtraction is a count-space operation. A normalized H5AD
        # may have valid RNA in X and raw counts in a layer; subtracting directly
        # from that logged X destroys its depth normalization.
        input_scale = assess_expression_scale(adata_combined)
        normalized_input = input_scale['x_verdict'] == 'log'
        if normalized_input:
            if input_scale['counts_verdict'] != 'counts':
                raise ValueError('Ambient RNA correction of log-normalized RNA requires '
                                 "raw counts in layers['counts']. Supply the raw-count layer "
                                 'or disable ambient correction; logged RNA is not subtracted.')
            print("[ambient] Using layers['counts']; RNA will be regenerated with CP10k + log1p.")
            adata_combined.X = adata_combined.layers['counts']
        corrected = ambient_subtract.process_anndata(
            adata_combined,
            rho=ambient_rho,
            library_col=library_col,
            outdir=Path(ambient_dir),
            write_individual=False,
            write_merged=False,
            merged_filename="ambient_corrected_merged.h5ad",
            inplace=True,
            store_corrected_layer=not ambient_memory_efficient,
        )
        if corrected is None:
            raise RuntimeError("Ambient RNA correction did not return a corrected AnnData object.")
        if normalized_input:
            corrected.layers['counts'] = corrected.X
            workspace = getattr(corrected, '_matrix_workspace', None)
            corrected.X = (workspace.copy_matrix(corrected.X) if workspace else corrected.X.copy())
            normalize_adata(corrected)
            corrected.uns['soupx_correction'].update(
                input_source='layers/counts', rna_normalization='CP10k + log1p')
            print('[ambient] Regenerated normalized RNA; corrected counts and soupx_raw are retained.')
        corrected.var_names_make_unique()
        print(f"[INFO] Ambient RNA correction complete. Corrected adata shape: "
              f"{corrected.shape} (cells x genes)")
        return corrected

    if adata is not None and h5ad_file is not None:
        raise ValueError("Pass an in-memory adata or an h5ad_file, not both.")
    if adata is not None and reference_genes_only:
        raise ValueError("reference_genes_only reads a subset of an h5ad file; it does not apply "
                         "to an in-memory adata.")

    if h5ad_file is not None or adata is not None:
        if adata is not None:
            adata_combined = adata
            source_label = "in-memory AnnData"
        elif reference_genes_only:
            adata_combined = _read_h5ad_reference_genes(h5ad_file, cellharmony_ref)
            source_label = os.path.basename(h5ad_file)
        else:
            if bounded_h5ad:
                from .mapped_h5ad import Workspace
                adata_combined = Workspace(os.path.join(output_dir, '.h5ad_work')).load(h5ad_file)
                print('[mem] H5AD matrices use disk-backed arrays; QC reads bounded row blocks.')
            else:
                adata_combined = sc.read_h5ad(h5ad_file)
            source_label = os.path.basename(h5ad_file)
        if qc_normalized_input:
            from .existing_inputs import select_counts
            select_counts(adata_combined, existing_counts_source or "auto")
        apply_gene_translation(adata_combined, translation_map, source_label)
        adata_combined.var_names_make_unique()
        print(f"reimported adata shape: {adata_combined.shape} (cells x genes)")
        adata_combined = _apply_ambient_correction(adata_combined)
        pre_qc_scale = assess_expression_scale(adata_combined)
        pre_qc_shape = adata_combined.shape
        if qc_normalized_input:
            # Opt-in for Use Existing only. Preserve normalized X, but apply the
            # requested count predicates to genuine counts when available.
            if pre_qc_scale["x_verdict"] != "counts" and pre_qc_scale["counts_verdict"] != "counts":
                if min_counts or (mit_percent is not None and mit_percent < 100):
                    raise ValueError("Requested count/mitochondrial QC requires counts in X or layers['counts']. "
                                     "For normalized-only input, supply counts or set Min counts=0 and Mito %=100.")
                mit_percent = None
            print("[qc] Use Existing: applying requested QC without re-normalizing normalized RNA.")
            adata_combined = _apply_qc_filters(adata_combined)
        elif pre_qc_scale["skip_qc"]:
            print("...skipping QC: input is already scaled and log-transformed")
        else:
            print("...performing QC")
            adata_combined = _apply_qc_filters(adata_combined)
    else:
        if concat_batch_size and not concat_on_disk:
            print("[warn] --concat_batch_size ignored unless --concat_on_disk is set.")
            concat_batch_size = 0
        use_on_disk = bool(concat_on_disk)
        adata_list = []
        load_start = time.time()
        _log_step("start loading inputs")

        def _load_adata(path, sample_name_override=None):
            if path.endswith(".h5"):
                sample_name = os.path.basename(path).replace(".h5", "")
                from altanalyze3.components.cellHarmony.input_validation import validate_10x_h5
                validate_10x_h5(path)
                adata_local = sc.read_10x_h5(path)
            elif path.endswith(".h5ad"):
                adata_local = sc.read_h5ad(path)
                sample_name = os.path.basename(path).replace(".h5ad", "")
                group_name = sample_name.split('__')[0] if '__' in sample_name else '_'.join(sample_name.split('_')[:-1])
                if append_obs_field is not None:
                    if append_obs_field not in adata_local.obs.columns:
                        raise ValueError(f"Field '{append_obs_field}' not found in adata.obs columns for {sample_name}.")
                    appended_values = adata_local.obs[append_obs_field].astype(str).tolist()
                    adata_local.obs_names = [f"{bc}.{val}" for bc, val in zip(adata_local.obs_names, appended_values)]
            elif path.endswith((
                "_filtered_matrix.mtx.gz", "_counts.mtx.gz", "_matrix.mtx.gz",
                "filtered_matrix.mtx.gz", "matrix.mtx.gz", "matrix.mtx", "quants_mat.mtx"
            )):
                suffixes = [
                    "_filtered_matrix.mtx.gz", "_counts.mtx.gz", "_matrix.mtx.gz",
                    "filtered_matrix.mtx.gz", "matrix.mtx.gz", "matrix.mtx", "quants_mat.mtx"
                ]
                suffix = next(s for s in suffixes if path.endswith(s))
                prefix = path[:-len(suffix)]
                if path.endswith(".gz"):
                    barcodes = prefix + ("_barcodes.tsv.gz" if any(path.endswith(f"_{s}") for s in ["filtered_matrix.mtx.gz", "counts.mtx.gz", "matrix.mtx.gz"]) else "barcodes.tsv.gz")
                    feature_options = [prefix + "_features.tsv.gz", prefix + "_genes.tsv.gz",
                                    prefix + "features.tsv.gz", prefix + "genes.tsv.gz"]
                else:
                    barcodes = prefix + (
                        "_barcodes.tsv"
                        if any(path.endswith(f"_{s}") for s in ["matrix.mtx"])
                        else (
                            "quants_mat_rows.txt"
                            if path.endswith("quants_mat.mtx") 
                            else "barcodes.tsv"
                        )
                    )
                    feature_options = [
                        prefix + "_features.tsv", prefix + "_genes.tsv",
                        prefix + "features.tsv", prefix + "genes.tsv",
                        prefix + "quants_mat_cols.txt" 
                    ]
                features = next((f for f in feature_options if os.path.exists(f)), None)
                if not features:
                    raise FileNotFoundError(f"Missing features or genes file for prefix: {prefix}")
                if not os.path.exists(barcodes):
                    raise FileNotFoundError(f"Missing barcodes file for prefix: {prefix}")
                tmpdir = tempfile.TemporaryDirectory()
                tmp_path = tmpdir.name
                matrix_dest = os.path.join(tmp_path, "matrix.mtx.gz" if path.endswith(".gz") else "matrix.mtx")
                shutil.copy(path, matrix_dest)
                shutil.copy(barcodes, os.path.join(tmp_path, os.path.basename(barcodes)))
                shutil.copy(features, os.path.join(tmp_path, "features.tsv.gz" if features.endswith(".gz") else "features.tsv"))
                if os.path.basename(path) in ("matrix.mtx", "matrix.mtx.gz"):
                    base_dir = os.path.dirname(path)
                    sample_name = os.path.basename(os.path.normpath(base_dir))
                else:
                    sample_name = os.path.basename(prefix)
                try:
                    adata_local = sc.read_10x_mtx(tmp_path, var_names='gene_symbols')
                    attach_secondary_feature_ids(adata_local, path)
                except Exception:
                    from scipy.io import mmread
                    from anndata import AnnData 
                    matrix_file = "matrix.mtx.gz" if path.endswith(".gz") else "matrix.mtx"
                    matrix = mmread(os.path.join(tmp_path, matrix_file)).tocsr()
                    if "quants_mat" not in os.path.basename(path):
                        matrix = matrix.T
                    barcodes_df = pd.read_csv(
                        os.path.join(tmp_path, os.path.basename(barcodes)), header=None
                    )
                    barcodes_list = barcodes_df[0].astype(str).tolist()
                    feature_file = "features.tsv.gz" if features.endswith(".gz") else "features.tsv"
                    genes_df = pd.read_csv(
                        os.path.join(tmp_path, feature_file), sep='\t', header=None
                    )
                    if genes_df.shape[1] != 2:
                        gene_ids = genes_df[0].astype(str).tolist()
                        gene_symbols = genes_df[0].astype(str).tolist()
                    else:
                        gene_ids = genes_df[0].astype(str).tolist()
                        gene_symbols = genes_df[1].astype(str).tolist()
                    if matrix.shape[0] != len(barcodes_list):
                        raise ValueError(f"Mismatch between number of cells ({matrix.shape[0]}) and barcodes ({len(barcodes_list)})")
                    if matrix.shape[1] != len(gene_symbols):
                        raise ValueError(f"Mismatch between number of genes ({matrix.shape[1]}) and features ({len(gene_symbols)})")
                    adata_local = AnnData(X=matrix)
                    adata_local.obs_names = barcodes_list
                    adata_local.var_names = gene_symbols
                    adata_local.var["gene_ids"] = gene_ids
            elif os.path.isdir(path):
                suffixes = (
                    "_filtered_matrix.mtx.gz", "_counts.mtx.gz", "_matrix.mtx.gz",
                    "filtered_matrix.mtx.gz", "matrix.mtx.gz", "matrix.mtx", "quants_mat.mtx"
                )
                matrix_candidates = sorted(
                    os.path.join(path, name)
                    for name in os.listdir(path)
                    if name.endswith(suffixes)
                )
                if not matrix_candidates:
                    raise FileNotFoundError(f"No compatible matrix file found in directory: {path}")
                return _load_adata(matrix_candidates[0], sample_name_override=sample_name_override)
            else:
                raise ValueError(f"Unsupported input: {path}")

            if sample_name_override:
                sample_name = str(sample_name_override)

            if not issparse(adata_local.X):
                adata_local.X = sp.csr_matrix(adata_local.X)
            else:
                adata_local.X = adata_local.X.tocsr()

            apply_gene_translation(adata_local, translation_map, sample_name)
            adata_local.var_names_make_unique()

            group_name = sample_name.split('__')[0] if '__' in sample_name else '_'.join(sample_name.split('_')[:-1])
            if sample_name and len(sample_name) > 0:
                adata_local.obs_names = [f"{bc}.{sample_name}" for bc in adata_local.obs_names]
            else:
                adata_local.obs_names = list(adata_local.obs_names)

            adata_local.obs["sample"] = sample_name
            adata_local.obs["group"] = group_name
            adata_local.obs["Library"] = sample_name
            return adata_local, sample_name

        used_stream = False
        if stream_10x_inputs:
            from altanalyze3.components.cellHarmony.merge_inputs import concat_matching_10x
            streamed = concat_matching_10x(h5_files, _load_adata)
            if streamed is not None:
                used_stream = True
                adata_combined = streamed
                _log_step("streamed matching 10x inputs", elapsed=time.time() - load_start)
            elif not use_on_disk:
                raise ValueError("Nonmatching 10x inputs require concat_on_disk=True for bounded import.")
            del streamed

        if not used_stream and use_on_disk:
            combined_path = os.path.join(output_dir, "combined_raw.h5ad")
            batch_size = int(concat_batch_size) if concat_batch_size else 50
            if batch_size <= 0:
                batch_size = 50
            concat_tmpdir = tempfile.TemporaryDirectory(prefix="concat_batches_", dir=output_dir)
            print(
                "[INFO] Performing memory-efficient on-disk concatenation in batches "
                f"of {batch_size}; this can take a while."
            )

            def _concat_on_disk(inputs, output_path):
                if hasattr(ad, "experimental") and hasattr(ad.experimental, "concat_on_disk"):
                    ad.experimental.concat_on_disk(
                        inputs,
                        output_path,
                        max_loaded_elems=50_000_000,
                        label="sample",
                        join="outer",
                        fill_value=0
                    )
                    return
                raise RuntimeError(
                    "On-disk concatenation requires anndata.experimental.concat_on_disk. "
                    "Please upgrade anndata or disable concat_on_disk."
                )

            progress = tqdm(total=len(h5_files), desc="Loading input files")
            batch_files = []
            batch_index = 0
            concat_start = time.time()
            for start in range(0, len(h5_files), batch_size):
                batch_start = time.time()
                adata_list = []
                batch = h5_files[start:start + batch_size]
                for idx, entry in enumerate(batch, start=start + 1):
                    sample_start = time.time()
                    if isinstance(entry, (tuple, list)) and len(entry) >= 2:
                        path, sample_override = entry[0], entry[1]
                    else:
                        path, sample_override = entry, None
                    adata, sample_name = _load_adata(path, sample_name_override=sample_override)
                    adata_list.append(adata)
                    if verbose_import:
                        _log_step(
                            f"loaded {sample_name} shape={adata.shape}",
                            elapsed=time.time() - sample_start
                        )
                    progress.update(1)
                batch_concat_start = time.time()
                # A one-sample batch needs no concatenation or duplicate matrix.
                batch_adata = adata_list[0] if len(adata_list) == 1 else ad.concat(
                    adata_list, label="sample", join="outer", fill_value=0,
                )
                batch_path = os.path.join(concat_tmpdir.name, f"batch_concat_{batch_index}.h5ad")
                write_start = time.time()
                batch_adata.write(batch_path, compression="lzf")
                if verbose_import:
                    _log_step(
                        f"wrote batch {batch_index} -> {batch_path}",
                        elapsed=time.time() - write_start
                    )
                del batch_adata
                del adata_list
                del adata
                batch_files.append(batch_path)
                batch_index += 1
            progress.close()
            _log_step("completed batched in-memory concat", elapsed=time.time() - concat_start)
            if len(batch_files) == 1:
                shutil.copy(batch_files[0], combined_path)
            else:
                print(f"[INFO] Merging {len(batch_files)} batch files on disk...")
                _concat_on_disk(batch_files, combined_path)
            for path in batch_files:
                try:
                    os.remove(path)
                except OSError:
                    pass
            read_start = time.time()
            adata_combined = sc.read_h5ad(combined_path)
            _log_step("reloaded combined h5ad", elapsed=time.time() - read_start)
            concat_tmpdir.cleanup()
        elif not used_stream:
            for entry in tqdm(h5_files, desc="Loading input files"):
                sample_start = time.time()
                if isinstance(entry, (tuple, list)) and len(entry) >= 2:
                    path, sample_override = entry[0], entry[1]
                else:
                    path, sample_override = entry, None
                adata, sample_name = _load_adata(path, sample_name_override=sample_override)
                adata_list.append(adata)
                if verbose_import:
                    _log_step(
                        f"loaded {sample_name} shape={adata.shape}",
                        elapsed=time.time() - sample_start
                    )
            _log_step("completed input loading", elapsed=time.time() - load_start)

        if not used_stream and not use_on_disk:
            concat_start = time.time()
            _log_step("start in-memory concat")
            adata_combined = ad.concat(adata_list, label="sample", join="outer", fill_value=0)
            adata_list.clear()
            del adata
            _log_step("completed in-memory concat", elapsed=time.time() - concat_start)
        print(f"adata shape: {adata_combined.shape} (cells x genes)")

        adata_combined = _apply_ambient_correction(adata_combined)

        pre_qc_scale = assess_expression_scale(adata_combined)
        pre_qc_shape = adata_combined.shape
        if pre_qc_scale["skip_qc"]:
            print("[qc] skipped: input is already scaled and log-transformed")
        else:
            adata_combined = _apply_qc_filters(adata_combined)

    original_cell_adata = None
    metacell_membership = None
    metacell_aligned_adata = None
    cell_to_metacell_map = None
    cell_metacell_lookup = None

    if metacell_align:
        from altanalyze3.components.metacells.main import MetacellParams, assemble_metacells

        original_cell_adata = adata_combined.copy()

        metacell_params = MetacellParams(
            target_size=metacell_target_size,
            min_size=metacell_min_size,
            max_size=metacell_max_size,
            preserve_small=False,
            aggregation="sum",
            graph_algorithm=metacell_algorithm,
            resolution=None,
            resolution_steps=5,
            resolution_tolerance=0.15,
            n_neighbors=max(5, metacell_neighbors),
            neighbor_method="auto",
            neighbor_metric="euclidean",
            n_top_genes=max(200, metacell_hvg),
            n_pcs=max(10, metacell_pcs),
            pca_svd_solver="randomized",
            hvg_layer=None,
            expression_layer=None,
            use_raw=False,
            random_state=metacell_random_state,
            random_metacell_count=metacell_random_count if metacell_algorithm == "random" else None,
            random_cells_per_metacell=metacell_random_cells,
            random_sampling_with_replacement=metacell_random_replacement,
        )

        mc_start = time.time()

        metacell_adata, membership_df = assemble_metacells(
            adata_combined,
            params=metacell_params,
            boundary_columns=[],
            sample_column=None,
            cell_type_column=None,
        )

        mc_end = time.time()
        mc_duration = mc_end - mc_start
        n_cells = original_cell_adata.n_obs
        n_metacells = metacell_adata.n_obs
        size_stats = metacell_adata.obs['metacell_size']

        print(f"[metacell] generated {n_metacells} metacells from {n_cells} cells in {mc_duration:.1f}s")
        print(f"[metacell] size median={size_stats.median():.1f} range=({int(size_stats.min())}, {int(size_stats.max())})")

        if "gene_symbols" not in metacell_adata.var.columns:
            metacell_adata.var["gene_symbols"] = metacell_adata.var_names.astype(str)

        print(f"[metacell] algorithm={metacell_algorithm} target={metacell_target_size} min={metacell_min_size} max={metacell_max_size} neighbors={metacell_neighbors} hvg={metacell_hvg} pcs={metacell_pcs}")
        metacell_adata.uns["metacell_membership"] = membership_df
        metacell_path = os.path.join(output_dir, "metacells.h5ad")
        metacell_adata.write(metacell_path, compression="gzip")

        adata_combined = metacell_adata.copy()
        metacell_membership = membership_df.copy()
        cell_to_metacell_map = membership_df[['cell_barcode', 'metacell_id']].set_index('cell_barcode')['metacell_id']

    # retain the original counts in the h5ad in the new counts slot
    # If QC kept every row and column, X is unchanged. Reclassifying it would
    # repeat sampling/quantile allocations over tens of millions of values.
    _scale = pre_qc_scale if not metacell_align and adata_combined.shape == pre_qc_shape else assess_expression_scale(adata_combined)
    if _scale["x_verdict"] == "counts" or "counts" in adata_combined.layers:
        # only store X as "counts" when X really holds counts; otherwise a log matrix would be
        # labelled counts and every count-based step downstream would silently read log values
        if "counts" not in adata_combined.layers:
            workspace = getattr(adata_combined, '_matrix_workspace', None)
            adata_combined.layers["counts"] = (workspace.copy_matrix(adata_combined.X)
                                                if workspace else adata_combined.X.copy())
    else:
        print(f"[scale] not writing layers['counts'] from X: X looks like {_scale['x_verdict'].upper()}")

    if _scale["skip_normalization"]:
        print("[scale] skipping normalize_total and log1p")
    else:
        normalize_adata(adata_combined, show_progress=True)
    metacell_aligned_adata = adata_combined.copy() if metacell_align else None

    if export_h5ad:
        adata_combined.write(output_dir+"/combined_qc_normalized.h5ad", compression="gzip")

    if qc_only:
        print(f"[qc-only] no reference given; returning {adata_combined.n_obs} QC-retained cells "
              f"x {adata_combined.n_vars} genes without alignment")
        return (None, adata_combined) if return_adata else None

    marker_genes = reference_df.index
    alignment_workspace = getattr(adata_combined, '_matrix_workspace', None)
    bounded_cosine = alignment_workspace is not None and alignment_mode == 'cosine' and not export_cptt
    alignment_source = (ad.AnnData(X=sp.csr_matrix((0, adata_combined.n_vars)), var=adata_combined.var.copy())
                        if bounded_cosine else adata_combined)
    adata_filtered, genes_present, missing_genes = subset_to_reference_genes(
        alignment_source, marker_genes, copy_layers=alignment_mode != "cosine",
    )

    if missing_genes:
        print(f"Warning: {len(missing_genes)} marker genes not found in dataset and will be excluded out of {len(marker_genes)}.")
        print(f"(First 10) Missing genes: {sorted(missing_genes)[:10]}")

    if export_cptt and not metacell_align:
        cptt_df = pd.DataFrame(
            adata_filtered.X,
            index=adata_filtered.obs_names,
            columns=adata_filtered.var_names
        ).T
        cptt_df.insert(0, "UID", cptt_df.index)
        cptt_df.to_csv(output_dir+"/CPTT_matrix.txt", sep="\t", index=False)
    
    print('Aligning cells to reference...',alignment_mode)
    align_start_time = time.time()
    ref_matrix = reference_df.loc[genes_present].T
    query_index = adata_combined.obs_names if bounded_cosine else adata_filtered.obs_names

    if alignment_mode == "cosine":
        if bounded_cosine:
            symbols = (adata_combined.var['gene_symbols'].astype(str) if 'gene_symbols' in adata_combined.var
                       else adata_combined.var_names.astype(str))
            first = {}
            for i, symbol in enumerate(symbols):
                first.setdefault(symbol, i)
            columns = [first[g] for g in genes_present]
            best_matches = np.empty(adata_combined.n_obs, dtype=np.int64)
            alignment_scores = np.empty(adata_combined.n_obs, dtype=float)
            for start in range(0, adata_combined.n_obs, 4096):
                block = adata_combined.X[start:start + 4096, :][:, columns]
                best, scores = _cosine_best_matches(block, ref_matrix.values)
                best_matches[start:start + len(best)] = best
                alignment_scores[start:start + len(best)] = scores
                alignment_workspace.release_pages()
        else:
            best_matches, alignment_scores = _cosine_best_matches(adata_filtered.X, ref_matrix.values)
        assignments = ref_matrix.index[best_matches]
        z_diff = None  # not computed

    elif alignment_mode == "classic":
        # Pearson correlation + z-score diff
        query_matrix = pd.DataFrame(
            adata_filtered.X.toarray() if sp.issparse(adata_filtered.X) else adata_filtered.X,
            index=adata_filtered.obs_names,
            columns=adata_filtered.var_names
        )
        query_centered = query_matrix.sub(query_matrix.mean(axis=1), axis=0)
        ref_centered = ref_matrix.sub(ref_matrix.mean(axis=1), axis=0)
        query_std = query_centered.std(axis=1, ddof=0).replace(0, np.nan)
        ref_std = ref_centered.std(axis=1, ddof=0).replace(0, np.nan)
        norm_query = query_centered.div(query_std, axis=0)
        norm_ref = ref_centered.div(ref_std, axis=0)

        correlations = np.dot(norm_query.fillna(0).values, norm_ref.fillna(0).values.T) / query_matrix.shape[1]
        
        # Compute z-scores from correlations
        mean_corr = correlations.mean(axis=1)
        std_corr = correlations.std(axis=1)
        z_scores = (correlations - mean_corr[:, None]) / std_corr[:, None]
        
        # Assignments
        best_matches = np.argmax(z_scores, axis=1)
        second_matches = np.argsort(z_scores, axis=1)[:, -2]
        assignments = ref_matrix.index[best_matches]
        alignment_scores = correlations[np.arange(len(correlations)), best_matches]
        z_diff = z_scores[np.arange(len(z_scores)), best_matches] - z_scores[np.arange(len(z_scores)), second_matches]

    elif alignment_mode == "community":

        match_df = run_community_alignment(adata_filtered, ref_matrix)

        print("First few match_df CellBarcodes:", match_df['CellBarcode'].head().tolist())
        print("First few adata_combined.obs_names:", adata_combined.obs_names[:5].tolist())
        print("Do any barcodes match exactly?:", any(bc in match_df['CellBarcode'].values for bc in adata_combined.obs_names))

        assignments = match_df.set_index('CellBarcode').loc[adata_combined.obs_names, ref_name].values
        alignment_scores = match_df.set_index('CellBarcode').loc[adata_combined.obs_names, 'Similarity'].values
        z_diff = None
    else:
        raise ValueError(f"Invalid alignment_mode: {alignment_mode}")

    match_df = pd.DataFrame({
        "CellBarcode": query_index,
        ref_name: assignments,
        "AlignmentScore": alignment_scores
    })
    if alignment_mode == "cosine" and not export_cptt:
        # The reference subset is no longer needed, including before a possible
        # full-matrix cell filter below. UMAP builds its own feature subset.
        del adata_filtered

    if min_alignment_score is not None:
        before = match_df.shape[0]
        all_matches = match_df
        match_df = match_df[match_df["AlignmentScore"] >= min_alignment_score].copy()
        after = match_df.shape[0]
        print(f"[INFO] Applied min_alignment_score={min_alignment_score}. "
            f"Excluded {before - after} cells, kept {after}.")
        if unaligned_h5ad and before > after and not metacell_align:
            # The QC-passed cells the alignment cutoff drops, kept as their own h5ad so they can be
            # clustered without a reference (scALABLE-discover). X holds the counts the alignment
            # used (ambient-corrected when correction ran); soupx_raw, when present, the raw ones.
            dropped = ~adata_combined.obs_names.astype(str).isin(match_df["CellBarcode"].astype(str))
            workspace = getattr(adata_combined, '_matrix_workspace', None)
            _log_step(f"selecting {before - after} below-cutoff cells; "
                      f"backend={'disk-backed' if workspace else 'in-memory'}")
            excluded = (workspace.subset(adata_combined, np.flatnonzero(dropped))
                        if workspace else adata_combined[dropped])
            holds_counts = "counts" in excluded.layers
            out_matrix = excluded.layers["counts"] if holds_counts else excluded.X
            out = ad.AnnData(X=out_matrix if workspace else out_matrix.copy(),
                             obs=excluded.obs.copy(), var=excluded.var.copy())
            if "soupx_raw" in excluded.layers:
                out.layers["soupx_raw"] = (excluded.layers["soupx_raw"] if workspace
                                           else excluded.layers["soupx_raw"].copy())
            scores = all_matches.set_index("CellBarcode").loc[out.obs_names]
            out.obs[f"{ref_name}_best_match"] = scores[ref_name].astype(str).values
            out.obs["AlignmentScore"] = scores["AlignmentScore"].astype(float).values
            out.uns["cellHarmony_unaligned"] = {
                "reference": ref_name, "min_alignment_score": float(min_alignment_score),
                "cells": int(out.n_obs), "x": "counts" if holds_counts else "X as loaded (no counts layer)",
                "ambient_corrected": bool(ambient_correct_cutoff is not None),
            }
            out.write_h5ad(unaligned_h5ad, compression="lzf")
            print(f"[INFO] Wrote {out.n_obs} QC-passed cells below min_alignment_score="
                  f"{min_alignment_score} to {unaligned_h5ad}")
            del out, excluded, scores

    if metacell_align:
        if metacell_membership is None or original_cell_adata is None:
            raise RuntimeError("Metacell membership data not available for propagation.")

        metacell_assignments = match_df.set_index("CellBarcode")[ref_name]
        metacell_scores = match_df.set_index("CellBarcode")["AlignmentScore"]

        membership_df = metacell_membership.copy()
        membership_df = membership_df.rename(columns={"cell_barcode": "CellBarcode"})
        membership_df[ref_name] = membership_df["metacell_id"].map(metacell_assignments)
        membership_df["AlignmentScore"] = membership_df["metacell_id"].map(metacell_scores)
        membership_df = membership_df.dropna(subset=[ref_name])

        available_cells = original_cell_adata.obs_names.intersection(membership_df["CellBarcode"])
        membership_df = membership_df[membership_df["CellBarcode"].isin(available_cells)]

        match_df = membership_df[["CellBarcode", ref_name, "AlignmentScore"]].copy()
        match_df = match_df.drop_duplicates(subset="CellBarcode")

        cell_metacell_lookup = membership_df.set_index("CellBarcode")["metacell_id"]
        cell_to_metacell_map = cell_metacell_lookup

        adata_combined = original_cell_adata[match_df["CellBarcode"]].copy()
        _scale2 = assess_expression_scale(adata_combined)
        if _scale2["x_verdict"] == "counts" and "counts" not in adata_combined.layers:
            adata_combined.layers["counts"] = adata_combined.X.copy()
        if _scale2["skip_normalization"]:
            print("[scale] skipping normalize_total and log1p")
        else:
            normalize_adata(adata_combined, show_progress=False)

        marker_genes = reference_df.index
        adata_filtered, genes_present, _ = subset_to_reference_genes(adata_combined, marker_genes)
        if alignment_mode == "classic":
            query_matrix = pd.DataFrame(
                adata_filtered.X.toarray() if sp.issparse(adata_filtered.X) else adata_filtered.X,
                index=adata_filtered.obs_names,
                columns=adata_filtered.var_names
            )

    if alignment_mode == "community":
        ordered_match_df = match_df.sort_values(ref_name, ascending=False)
    else:
        ordered_match_df = pd.concat([
            match_df[match_df[ref_name] == pop].sort_values(ref_name, ascending=False)
            for pop in reference_df.columns if pop in match_df[ref_name].values
        ], ignore_index=True)

    _wanted = match_df.CellBarcode.astype(str).to_numpy()
    if adata_combined.n_obs == len(_wanted) and np.array_equal(
            adata_combined.obs_names.astype(str).to_numpy(), _wanted):
        print("[mem] every aligned cell is already present in order; skipping the reorder copy")
    else:
        workspace = getattr(adata_combined, '_matrix_workspace', None)
        _log_step(f"selecting {len(_wanted)} aligned cells; "
                  f"backend={'disk-backed' if workspace else 'in-memory'}")
        adata_combined = (workspace.subset(adata_combined, adata_combined.obs_names.get_indexer(match_df.CellBarcode))
                         if workspace else adata_combined[match_df.CellBarcode].copy())
    adata_combined.obs[ref_name] = match_df.set_index('CellBarcode').loc[adata_combined.obs_names][ref_name]

    if export_cptt and metacell_align:
        cptt_df = pd.DataFrame(
            adata_filtered.X,
            index=adata_filtered.obs_names,
            columns=adata_filtered.var_names
        ).T
        cptt_df.insert(0, "UID", cptt_df.index)
        cptt_df.to_csv(output_dir+"/CPTT_matrix.txt", sep="\t", index=False)

    ordered_match_df.to_csv(output_dir + "/cellHarmony_lite_assignments.txt", sep="\t", index=False)
    print(f"Cosine similarity computation completed in {time.time() - align_start_time:.2f} seconds.")
    print("Assignment summary (cells per reference state):")
    print(match_df[ref_name].value_counts().to_string())

    if generate_umap:
        try:
            # umap-learn imports umap.parametric_umap, which imports TensorFlow, whose
            # dtypes.py calls np.dtypes. numpy adds that attribute at 2.0, so on numpy 1.x the
            # import raises AttributeError and the whole UMAP step is skipped. An empty namespace
            # makes TensorFlow's hasattr check return False, which is the answer it expects on an
            # older numpy. Nothing else reads np.dtypes here.
            import types as _types
            if not hasattr(np, "dtypes"):
                np.dtypes = _types.SimpleNamespace()
                print("[umap] numpy %s predates np.dtypes; added an empty namespace so "
                      "umap-learn can import" % np.__version__)
            os.chdir(output_dir)

            def downsample_barcodes_per_group(labels, max_cells=50):
                """Return the chosen barcodes. The old code copied the whole object to
                every-state-with-10-cells, then downsampled the copy. That first copy held
                1.68M cells across 36,212 genes with a counts layer, cost 138 GB and killed
                job 1203663. Choosing barcodes first costs an index."""
                idx = []
                for group in labels.value_counts().index:
                    cells = labels.index[labels == group].to_numpy()
                    idx.extend(np.random.choice(cells, min(len(cells), max_cells), replace=False))
                return idx

            _labels = adata_combined.obs[ref_name].astype(str)
            _kept_states = _labels.value_counts()[lambda x: x >= 10].index
            _labels = _labels[_labels.isin(_kept_states)]
            _picked = downsample_barcodes_per_group(_labels, max_cells=150)
            print("[umap] marker subset: %d cells across %d states with 10 or more cells"
                  % (len(_picked), len(_kept_states)))
            adata_filtered = adata_combined[_picked].copy()

            if umap_features == "reference":
                # Embed on the reference marker genes themselves, so the UMAP answers to the
                # same features the alignment used. No query-derived marker discovery enters
                # the embedding, and no unsupervised clustering runs.
                umap_genes = [g for g in reference_df.index.astype(str)
                              if g in set(adata_combined.var_names.astype(str))]
                print("[umap] feature set = reference genes only: %d of %d %s genes are "
                      "present in the query" % (len(umap_genes), reference_df.shape[0], ref_name))
                if len(umap_genes) == 0:
                    raise ValueError(
                        "No reference gene is present in the query, so no UMAP can be built "
                        "from the reference feature set.")
                if len(umap_genes) < 0.5 * reference_df.shape[0]:
                    print("[umap] WARNING fewer than half of the reference genes are present. "
                          "Check the gene identifier type before you read the embedding.")
            else:
                sc.tl.rank_genes_groups(adata_filtered, groupby=ref_name, method='wilcoxon', use_raw=False)
                save_marker_genes(adata_filtered, ref_name, os.path.join(output_dir, 'supervised_markers.txt'))

                deg_results = pd.DataFrame(adata_filtered.uns['rank_genes_groups']['names'])

                markers = list(set([gene for col in deg_results.columns for gene in deg_results[col][:10]]))
                excluded_prefixes = ('mt-', 'rp', 'xist')
                markers = [gene for gene in markers if not gene.lower().startswith(excluded_prefixes) and gene in adata_filtered.var_names]

                adata_markers = adata_filtered[:, markers].copy()
                sc.pp.pca(adata_markers, n_comps=50)
                sc.pp.neighbors(adata_markers)

                sc.tl.umap(adata_markers)
                umap_genes = markers
                print("[umap] feature set = query-derived markers: %d genes" % len(umap_genes))

            # Carry X alone. adata_combined[:, genes].copy() also copies layers['counts'],
            # which doubles the cost for a matrix the UMAP never reads.
            _view = adata_combined[:, umap_genes]
            adata_all_cells = ad.AnnData(X=_view.X.copy(),
                                         obs=_view.obs[[ref_name]].copy(),
                                         var=_view.var.copy())
            del _view
            print("[umap] embedding matrix: %d cells x %d genes, layers dropped"
                  % (adata_all_cells.n_obs, adata_all_cells.n_vars))

            n_comps = min(50, adata_all_cells.n_vars - 1, adata_all_cells.n_obs - 1)
            sc.pp.pca(adata_all_cells, n_comps=n_comps) ### Segmentation fault: 11 - leaked semaphore - if library mismatch

            sc.pp.neighbors(adata_all_cells)
            # umap_init "spectral" is umap-learn's default. It calls
            # umap.spectral._spectral_layout -> scipy.sparse.linalg.eigsh -> ARPACK, and
            # ARPACK in scipy 1.17.1 segfaults on a large graph. Job 1207046 died there on
            # 2026-08-31 with 1,685,272 cells; the fatal-error dump named
            # arpack.py:584 in iterate. Initialization only sets UMAP's starting
            # coordinates, so "random" is a legitimate alternative and umap-learn itself
            # falls back to it when spectral fails.
            if umap_init == "spectral" and adata_all_cells.n_obs > 500000:
                print("[umap] WARNING init 'spectral' runs ARPACK through "
                      "scipy.sparse.linalg.eigsh on %d cells. ARPACK in scipy 1.17.1 "
                      "segfaults at this size. Pass --umap_init random to skip it."
                      % adata_all_cells.n_obs)
            print("[umap] initialization: %s" % umap_init)
            sc.tl.umap(adata_all_cells, init_pos=umap_init)

            coords = adata_all_cells.obsm['X_umap']
            adata_combined.obs['UMAP-X'] = coords[:, 0]
            adata_combined.obs['UMAP-Y'] = coords[:, 1]
            adata_combined.obsm['X_umap'] = coords

            # Write the coordinates as text first, so a later failure in the plotting or
            # heatmap steps cannot cost the embedding.
            write_umap_coordinates(
                adata_combined, ref_name, output_dir, coords=coords,
                source=("reference-gene" if umap_features == "reference" else "marker-gene"))

            ensure_category_palette(adata_combined, ref_name)
            sc.pl.umap(adata_combined, color=ref_name,
                save=f"_UMAP.pdf", show=False, legend_loc='on data',
                legend_fontsize=3,legend_fontweight='normal')
        except Exception as e:
            import traceback
            print(f"UMAP generation step skipped due to error: {e}")
            traceback.print_exc()

        # The marker table and its heatmap run after the coordinates are on disk. The old
        # code put them inside the same try, so a heatmap error printed one line and threw
        # the UMAP away with it.
        try:
            os.chdir(output_dir)
            if "adata_filtered" not in locals() or ref_name not in adata_filtered.obs.columns:
                raise RuntimeError(
                    "the downsampled per-state object was never built, so no marker table or "
                    "heatmap can be produced")
            if umap_features == "reference":
                sc.tl.rank_genes_groups(adata_filtered, groupby=ref_name, method='wilcoxon', use_raw=False)
                save_marker_genes(adata_filtered, ref_name, os.path.join(output_dir, 'supervised_markers.txt'))
            sc.pl.rank_genes_groups_heatmap(
                adata_filtered,
                show=False,
                save=f"_heatmap.pdf",
                standard_scale='var',
                dendrogram=False,
                swap_axes=True,
                var_group_rotation=90,
            )
        except Exception as e:
            import traceback
            print(f"Marker heatmap step skipped due to error: {e}")
            traceback.print_exc()

    elif export_umap:
        # Export coordinates the input h5ad already carries, without recomputing anything.
        write_umap_coordinates(adata_combined, ref_name, output_dir)


    if unsupervised_cluster:
        os.chdir(output_dir)
        if metacell_align:
            adata_unsup_metacell = metacell_aligned_adata.copy()
            sc.pp.highly_variable_genes(adata_unsup_metacell, min_mean=0.0125, max_mean=3, min_disp=0.5)
            adata_unsup_metacell = adata_unsup_metacell[:, adata_unsup_metacell.var.highly_variable].copy()
            sc.pp.scale(adata_unsup_metacell, max_value=10)
            sc.pp.pca(adata_unsup_metacell, n_comps=50)
            sc.pp.neighbors(adata_unsup_metacell)
            sc.tl.umap(adata_unsup_metacell)
            sc.tl.leiden(adata_unsup_metacell, flavor="leidenalg", resolution=leiden_resolution)
            print(f'[metacell] unsupervised clustering performed on metacells (resolution={leiden_resolution})')
            ensure_category_palette(adata_unsup_metacell, 'leiden')

            metacell_cluster_map = adata_unsup_metacell.obs['leiden'].astype(str).to_dict()
            pd.DataFrame({
                "metacell_id": adata_unsup_metacell.obs_names,
                "leiden": adata_unsup_metacell.obs['leiden'].astype(str).values
            }).to_csv(os.path.join(output_dir, "metacell_leiden_clusters.tsv"), sep="\t", index=False)

            if cell_to_metacell_map is not None:
                cell_clusters = [
                    metacell_cluster_map.get(cell_to_metacell_map.get(bc), "NA")
                    for bc in adata_combined.obs_names
                ]
            else:
                cell_clusters = ["NA"] * adata_combined.n_obs
            adata_combined.obs['scanpy-leiden'] = pd.Series(cell_clusters, index=adata_combined.obs_names).astype(str)

            adata_unsup_cells = adata_combined.copy()
            sc.pp.highly_variable_genes(adata_unsup_cells, min_mean=0.0125, max_mean=3, min_disp=0.5)
            adata_unsup_cells = adata_unsup_cells[:, adata_unsup_cells.var.highly_variable].copy()
            sc.pp.scale(adata_unsup_cells, max_value=10)
            sc.pp.pca(adata_unsup_cells, n_comps=50)
            sc.pp.neighbors(adata_unsup_cells)
            sc.tl.umap(adata_unsup_cells)
            adata_unsup_cells.obs['leiden'] = adata_combined.obs['scanpy-leiden'].reindex(adata_unsup_cells.obs_names).astype(str)

            adata_combined.obsm['X_umap_leiden'] = adata_unsup_cells.obsm['X_umap']
            adata_combined.obs['UMAP_leiden_X'] = adata_unsup_cells.obsm['X_umap'][:, 0]
            adata_combined.obs['UMAP_leiden_Y'] = adata_unsup_cells.obsm['X_umap'][:, 1]

            unique_clusters = adata_unsup_cells.obs['leiden'].dropna().unique()
            if len(unique_clusters) > 1:
                sc.tl.rank_genes_groups(adata_unsup_cells, groupby='leiden', method='wilcoxon', use_raw=False)
                save_marker_genes(adata_unsup_cells, 'leiden', os.path.join(output_dir, 'unsupervised_markers.txt'))
                ensure_category_palette(adata_unsup_cells, 'leiden')

                sc.pl.umap(
                    adata_unsup_cells,
                    color='leiden',
                    save="_unsupervised_umap.pdf",
                    show=False,
                    legend_loc='on data',
                    legend_fontsize=5,
                    legend_fontweight='normal',
                )

                sc.pl.rank_genes_groups_heatmap(
                    adata_unsup_cells,
                    groupby='leiden',
                    n_genes=5,
                    show=False,
                    save="_unsupervised_heatmap.pdf",
                    standard_scale='var',
                    dendrogram=False,
                    swap_axes=True,
                    var_group_rotation=0,
                )
            else:
                print("[INFO] Skipping unsupervised marker discovery (insufficient metacell clusters).")
            adata_unsup = adata_unsup_cells
        else:
            adata_unsup = adata_combined.copy()
            sc.pp.highly_variable_genes(adata_unsup, min_mean=0.0125, max_mean=3, min_disp=0.5)
            adata_unsup = adata_unsup[:, adata_unsup.var.highly_variable].copy()
            sc.pp.scale(adata_unsup, max_value=10)
            sc.pp.pca(adata_unsup, n_comps=50)
            sc.pp.neighbors(adata_unsup)
            sc.tl.umap(adata_unsup)
            sc.tl.leiden(adata_unsup, flavor="leidenalg", resolution=leiden_resolution)
            n_clusters = adata_unsup.obs['leiden'].nunique()
            n_cells = adata_unsup.n_obs
            print(f"[cell] Unsupervised clustering completed: {n_clusters} clusters from {n_cells} cells (resolution={leiden_resolution})")
            print('[cell] unsupervised clustering performed on individual cells')

            sc.tl.rank_genes_groups(adata_unsup, groupby='leiden', method='wilcoxon', use_raw=False)
            save_marker_genes(adata_unsup, 'leiden', os.path.join(output_dir, 'unsupervised_markers.txt'))

            ensure_category_palette(adata_unsup, 'leiden')
            sc.pl.umap(adata_unsup, color='leiden', save="_unsupervised_umap.pdf",
                show=False, legend_loc='on data', legend_fontsize=5,legend_fontweight='normal')

            sc.pl.rank_genes_groups_heatmap(
                adata_unsup,
                groupby='leiden',
                n_genes=5,
                show=False,
                save="_unsupervised_heatmap.pdf",
                standard_scale='var',
                dendrogram=False,
                swap_axes=True,
                var_group_rotation=0,
            )
            adata_combined.obs['scanpy-leiden'] = adata_unsup.obs['leiden']

    adata_combined.uns["lineage_order"] = reference_df.columns.tolist()

    if save_adata:
        # If unsupervised clustering was run, merge leiden clusters into adata_combined before saving
        if unsupervised_cluster and 'leiden' in adata_unsup.obs.columns:
            adata_combined.obs['scanpy-leiden'] = adata_unsup.obs['leiden']
            coords_unsup = adata_unsup.obsm['X_umap']
            adata_combined.obsm['X_umap_leiden'] = coords_unsup
            adata_combined.obs['UMAP_leiden_X'] = coords_unsup[:, 0]
            adata_combined.obs['UMAP_leiden_Y'] = coords_unsup[:, 1]

            # Export leiden results to a tsv
            leiden_export = pd.DataFrame({
                "CellBarcode": adata_unsup.obs_names,
                "Leiden": adata_unsup.obs['leiden'].values,
                "UMAP_X": coords_unsup[:, 0],
                "UMAP_Y": coords_unsup[:, 1]
            })
            leiden_export.to_csv(
                os.path.join(output_dir, "unsupervised_leiden_clusters.tsv"),
                sep="\t", index=False
            )

        adata_combined.write(os.path.join(output_dir, "combined_with_umap_and_markers.h5ad"), compression="gzip")


    print(f"Analysis completed in {time.time() - start_time:.2f} seconds.")
    if return_adata:
        return ordered_match_df, adata_combined
    return ordered_match_df

def _read_h5ad_reference_genes(h5ad_file, cellharmony_ref):
    """Read only the reference genes of an h5ad, so a 20 GB file never enters memory whole.

    Alignment uses the genes the reference and the query share, so every other column is read and
    discarded. This opens the file backed, takes the column indices of the reference genes, and
    materialises that slice alone. A 1.7 million cell file restricted to 4,495 genes costs about a
    hundredth of the full matrix.

    obs is carried in full, because the barcodes are the output. var is carried for the kept genes.
    layers are dropped: the caller works on X, and a counts layer would double the cost.
    """
    import anndata as ad
    import h5py as _h5py
    import numpy as _np
    import pandas as _pd
    import scipy.sparse as _sp

    ref_genes = _pd.read_csv(cellharmony_ref, sep="\t", index_col=0, usecols=[0])
    want = set(str(g) for g in ref_genes.index)
    with _h5py.File(h5ad_file, "r") as handle:
        key = handle["var"].attrs.get("_index", "_index")
        key = key.decode() if isinstance(key, bytes) else str(key)
        var_names = _np.array([x.decode() if isinstance(x, bytes) else x
                               for x in handle["var"][key][:]])
    keep = _np.where(_np.isin(var_names, list(want)))[0]
    if keep.size == 0:
        raise ValueError("no reference gene is present in %s" % h5ad_file)
    backed = ad.read_h5ad(h5ad_file, backed="r")
    print("[mem] reading %s restricted to %d of %d genes present in the reference"
          % (os.path.basename(h5ad_file), keep.size, var_names.size))
    X = backed[:, keep].to_memory().X
    if _sp.issparse(X):
        X = X.tocsr()
    out = ad.AnnData(X=X, obs=backed.obs.copy(),
                     var=backed.var.iloc[keep].copy())
    backed.file.close()
    return out


def load_gene_translation(translation_path):
    """Load a two-column gene translation file (e.g., Ensembl → Symbol)."""
    df = pd.read_csv(translation_path, sep='\t', header=None, names=["source", "target"])
    df = df.dropna().drop_duplicates()
    translation_map = dict(zip(df["source"].astype(str), df["target"].astype(str)))
    print(f"[INFO] Loaded gene translation table: {len(translation_map)} mappings")
    return translation_map


def apply_gene_translation(adata, translation_map, sample_label=None):
    """Apply a gene translation map to an AnnData object."""
    sample_label = sample_label or "dataset"

    if "gene_symbols" not in adata.var.columns:
        adata.var["gene_symbols"] = adata.var_names.astype(str)

    if translation_map is None:
        return 0

    original_names = adata.var_names.astype(str)
    translated_names = []
    updated_count = 0

    for name in original_names:
        translated = translation_map.get(name, name)
        if translated != name:
            updated_count += 1
        translated_names.append(str(translated))

    adata.var["source_gene_id"] = original_names
    adata.var["gene_symbols"] = translated_names
    adata.var_names = pd.Index(translated_names)

    if updated_count:
        print(f"[INFO] Applied gene translation for {sample_label}: {updated_count} IDs updated")
    else:
        print(f"[INFO] Gene translation file provided but no IDs matched for {sample_label}")

    return updated_count


def _cosine_best_matches(query, reference, chunk_size=4096):
    """Align in row blocks, bounding the dense cells-by-reference score matrix."""
    ref_norms = np.linalg.norm(reference, axis=1)
    ref_norms[ref_norms == 0] = 1.0
    ref_norm = reference / ref_norms[:, None]
    chunk_size = min(chunk_size, max(1, 4_000_000 // max(1, reference.shape[0])))
    matches = np.empty(query.shape[0], dtype=np.int64)
    scores = np.empty(query.shape[0], dtype=np.result_type(query.dtype, ref_norm.dtype, np.float32))
    for start in range(0, query.shape[0], chunk_size):
        end = min(start + chunk_size, query.shape[0])
        block = query[start:end]
        if sp.issparse(block):
            block = block.tocsr()
            norms = np.sqrt(block.multiply(block).sum(axis=1)).A1
            norms[norms == 0] = 1.0
            normalized = sp.diags(1.0 / norms).dot(block)
        else:
            norms = np.linalg.norm(block, axis=1)
            norms[norms == 0] = 1.0
            normalized = block / norms[:, None]
        similarities = np.asarray(normalized.dot(ref_norm.T))
        best = np.argmax(similarities, axis=1)
        matches[start:end] = best
        scores[start:end] = similarities[np.arange(end - start), best]
    return matches, scores


def subset_to_reference_genes(adata, reference_genes, *, copy_layers=True):
    """Subset AnnData to genes present in the reference, using gene symbols when available."""
    if isinstance(reference_genes, pd.Index):
        reference_genes = reference_genes.tolist()

    if "gene_symbols" in adata.var.columns:
        symbol_values = adata.var["gene_symbols"].astype(str).tolist()
    else:
        symbol_values = adata.var_names.astype(str).tolist()

    symbol_to_var = {}
    for var_name, symbol in zip(adata.var_names.tolist(), symbol_values):
        if symbol is None:
            continue
        symbol_str = str(symbol)
        if not symbol_str or symbol_str.lower() == "nan":
            continue
        if symbol_str not in symbol_to_var:
            symbol_to_var[symbol_str] = var_name

    matched_symbols = [gene for gene in reference_genes if gene in symbol_to_var]
    missing_symbols = [gene for gene in reference_genes if gene not in symbol_to_var]

    if not matched_symbols:
        raise ValueError("No overlapping genes between the dataset and the reference after translation.")

    selected_var_names = [symbol_to_var[gene] for gene in matched_symbols]
    if copy_layers:
        filtered = adata[:, selected_var_names].copy()
    else:
        # Alignment consumes X alone. AnnData.copy also copies every count layer
        # and raw, often tripling the reference-gene subset's memory footprint.
        columns = adata.var_names.get_indexer(selected_var_names)
        filtered = ad.AnnData(X=adata.X[:, columns], obs=adata.obs.copy(),
                            var=adata.var.iloc[columns].copy())
    filtered.var_names = pd.Index(matched_symbols)
    filtered.var["gene_symbols"] = matched_symbols

    return filtered, matched_symbols, missing_symbols


def read_bulk_counts(counts_file):
    """Read a bulk RNA-seq counts table as a samples x genes AnnData.

    A text table holds genes as rows and samples as columns, gene IDs in the first column (the
    AltAnalyze layout; comma-delimited when the name ends in .csv, tab-delimited otherwise). An
    h5ad holds samples x genes with the counts in X.
    """
    if counts_file.endswith(".h5ad"):
        bulk = sc.read_h5ad(counts_file)
        bulk = ad.AnnData(X=bulk.X.toarray() if sp.issparse(bulk.X) else np.asarray(bulk.X),
                          obs=pd.DataFrame(index=bulk.obs_names.astype(str)),
                          var=pd.DataFrame(index=bulk.var_names.astype(str)))
    else:
        table = pd.read_csv(counts_file, sep="," if counts_file.endswith(".csv") else "\t", index_col=0)
        non_numeric = [c for c in table.columns if not pd.api.types.is_numeric_dtype(table[c])]
        if non_numeric:
            raise ValueError(f"{counts_file}: every column after the gene IDs must hold sample counts; "
                             f"{len(non_numeric)} column(s) are not numeric, e.g. {non_numeric[:5]}")
        bulk = ad.AnnData(X=table.to_numpy(dtype=np.float64).T,
                          obs=pd.DataFrame(index=table.columns.astype(str)),
                          var=pd.DataFrame(index=table.index.astype(str)))
    bulk.X = np.asarray(bulk.X, dtype=np.float64)
    if np.isnan(bulk.X).any():
        raise ValueError(f"{counts_file}: {int(np.isnan(bulk.X).sum())} count values are missing (NaN)")
    return bulk


def deconvolve_bulk(counts_file, cellharmony_ref, output_dir="output", alignment_mode="cosine",
                    gene_translation_file=None):
    """Score every bulk RNA-seq sample against every reference cell state.

    The bulk counts take the single-cell path: gene translation, unique names, the shared scale
    classifier, then normalize_total to 10,000 and log1p. The score is the alignment metric over the
    genes the reference and the bulk table share: cosine similarity in "cosine" mode, Pearson
    correlation in "classic" mode. A score is a similarity, not a cell-state proportion. Cell QC
    does not apply, because a sample is not a cell.

    Writes cellHarmony_deconvolution_scores.txt: one row per cell state in reference order, one
    column per sample. A sample or state with no signal over the shared genes has an undefined
    score, written as NaN. Returns the scores as a DataFrame.
    """
    if alignment_mode not in ("cosine", "classic"):
        raise ValueError(f"deconvolution scores with alignment_mode 'cosine' or 'classic', not '{alignment_mode}'")
    output_dir = os.path.abspath(output_dir)
    os.makedirs(output_dir, exist_ok=True)
    reference_df = pd.read_csv(cellharmony_ref, sep='\t', index_col=0)

    bulk = read_bulk_counts(counts_file)
    print(f"[deconvolution] read {bulk.n_obs} samples x {bulk.n_vars} genes from {counts_file}")
    translation_map = None
    if gene_translation_file is not None:
        if not os.path.exists(gene_translation_file):
            raise FileNotFoundError(f"gene translation file not found: {gene_translation_file}")
        translation_map = load_gene_translation(gene_translation_file)
    apply_gene_translation(bulk, translation_map, os.path.basename(counts_file))
    bulk.var_names_make_unique()

    scale = assess_expression_scale(bulk)
    if scale["x_verdict"] != "counts":
        raise ValueError(f"--deconvolution needs bulk counts; the table looks {scale['x_verdict'].upper()} "
                         f"({scale['reports']['X'].get('reason', '')})")
    normalize_adata(bulk)

    filtered, genes_present, missing_genes = subset_to_reference_genes(bulk, reference_df.index)
    print(f"[deconvolution] {len(genes_present)} of {reference_df.shape[0]} reference genes are in the "
          f"bulk table; {len(missing_genes)} are missing and excluded")
    query = np.asarray(filtered.X, dtype=np.float64)
    reference = reference_df.loc[genes_present].to_numpy(dtype=np.float64).T

    if alignment_mode == "cosine":
        query_scale = np.linalg.norm(query, axis=1)
        reference_scale = np.linalg.norm(reference, axis=1)
        products = query @ reference.T
    else:
        query = query - query.mean(axis=1, keepdims=True)
        reference = reference - reference.mean(axis=1, keepdims=True)
        query_scale = query.std(axis=1)
        reference_scale = reference.std(axis=1)
        products = (query @ reference.T) / query.shape[1]
    undefined_samples = query_scale == 0
    undefined_states = reference_scale == 0
    with np.errstate(divide="ignore", invalid="ignore"):
        scores = products / np.outer(query_scale, reference_scale)
    scores[undefined_samples, :] = np.nan
    scores[:, undefined_states] = np.nan
    if undefined_samples.any() or undefined_states.any():
        print(f"[deconvolution] WARNING undefined scores written as NaN: {int(undefined_samples.sum())} of "
              f"{bulk.n_obs} samples and {int(undefined_states.sum())} of {reference.shape[0]} states "
              "carry no signal over the shared genes")

    score_df = pd.DataFrame(scores.T, index=reference_df.columns, columns=bulk.obs_names)
    score_df.index.name = "UID"
    output_file = os.path.join(output_dir, "cellHarmony_deconvolution_scores.txt")
    score_df.to_csv(output_file, sep="\t")
    print(f"[deconvolution] wrote {score_df.shape[0]} cell states x {score_df.shape[1]} samples "
          f"({alignment_mode} scores) to {output_file}")
    for sample in score_df.columns:
        column = score_df[sample]
        if column.notna().any():
            print(f"[deconvolution] {sample}: top state {column.idxmax()} ({column.max():.4f})")
    return score_df


def get_h5_and_mtx_files(folder_path):
    """
    Recursively scans a directory for:
      - .h5 files
      - .h5ad files
      - 10x-style triplets: matrix.mtx (+ barcodes.tsv + genes.tsv/features.tsv)
      - .tar.gz/.tgz archives containing 10x-formatted content
    Returns a list of file paths (h5, h5ad, or matrix.mtx) or
    (path, sample_name) tuples when a two-column mapping file is provided.
    """

    import tarfile
    import tempfile

    results = []
    
    # Direct case: if folder_path is itself a file
    if os.path.isfile(folder_path):
        if folder_path.endswith((".h5", ".h5ad", ".mtx", ".mtx.gz")):
            return [folder_path]
        parsed_rows = []
        try:
            with open(folder_path, "r", encoding="utf-8") as handle:
                for line_num, line in enumerate(handle, start=1):
                    raw = line.strip()
                    if not raw or raw.startswith("#"):
                        continue
                    parts = raw.split("\t") if "\t" in raw else raw.split()
                    if len(parts) < 2:
                        raise ValueError(
                            f"Expected at least 2 columns in {folder_path} on line {line_num}"
                        )
                    parsed_rows.append((line_num, parts))
        except UnicodeDecodeError:
            parsed_rows = []
        if parsed_rows:
            verified_paths = []
            missing_paths = []
            for line_num, parts in parsed_rows:
                sample_name = str(parts[0]).strip()
                if not sample_name:
                    raise ValueError(
                        f"Missing sample name in {folder_path} on line {line_num}"
                    )
                raw_path = parts[1]
                expanded_path = os.path.expandvars(os.path.expanduser(raw_path))
                if not os.path.exists(expanded_path):
                    missing_paths.append(raw_path)
                else:
                    verified_paths.append((expanded_path, sample_name))
            if missing_paths:
                raise FileNotFoundError(
                    "Missing paths in the second column: " + ", ".join(missing_paths)
                )
            for verified, _sample_name in verified_paths:
                print(f"[cellHarmony] Verified input path: {verified}")
            return verified_paths

    # Walk all subdirectories
    for root, dirs, files in os.walk(folder_path):
        # h5 / h5ad
        for f in files:
            if f.endswith(".h5") or f.endswith(".h5ad"):
                results.append(os.path.join(root, f))

        # Check for matrix triplet
        if "matrix.mtx" in files or "matrix.mtx.gz" in files:
            # determine filenames in this folder
            gz = "matrix.mtx.gz" in files
            barcode_file = os.path.join(root, "barcodes.tsv.gz" if gz else "barcodes.tsv")
            feature_options = [
                os.path.join(root, "features.tsv.gz" if gz else "features.tsv"),
                os.path.join(root, "genes.tsv.gz" if gz else "genes.tsv"),
            ]
            features = next((f for f in feature_options if os.path.exists(f)), None)
            if os.path.exists(barcode_file) and features:
                mtx_name = "matrix.mtx.gz" if gz else "matrix.mtx"
                results.append(os.path.join(root, mtx_name))

        # Detect Alevin-Fry output folders
        if "quants_mat.mtx" in files:
            if all(os.path.exists(os.path.join(root, f)) for f in [
                "quants_mat.mtx", "quants_mat_cols.txt", "quants_mat_rows.txt"
            ]):
                results.append(root+"quants_mat.mtx")

        # Check for tarballs
        for f in files:
            if f.endswith((".tar.gz", ".tgz")):
                archive = os.path.join(root, f)
                with tarfile.open(archive, "r:gz") as tar:
                    members = tar.getnames()
                    extract_dirs = set(os.path.dirname(m) for m in members if m.endswith((".mtx.gz", ".tsv.gz")))
                    for subdir in extract_dirs:
                        if (
                            any(m.endswith(f"{subdir}/matrix.mtx.gz") for m in members) and
                            any(m.endswith(f"{subdir}/barcodes.tsv.gz") for m in members) and
                            (any(m.endswith(f"{subdir}/features.tsv.gz") for m in members) or
                             any(m.endswith(f"{subdir}/genes.tsv.gz") for m in members))
                        ):
                            tmpdir = tempfile.mkdtemp(prefix="mtx_")
                            tar.extractall(path=tmpdir)
                            extracted_path = os.path.join(tmpdir, subdir, "matrix.mtx.gz")
                            results.append(extracted_path)
                            break

    return sorted(results)


########## Dedicated Functions for cellHarony-community re-implementation

def run_community_alignment(adata, ref_matrix, num_neighbors=10, resolution=1.0, louvain_level=0):
    """
    Community alignment using sparse KNN + hierarchical Louvain + correlation to reference.

    Parameters:
        adata: AnnData (filtered, normalized)
        ref_matrix: DataFrame (cell states x genes)
        num_neighbors: int, neighbors for KNN
        resolution: float, Louvain resolution
        louvain_level: int, hierarchical level for Louvain

    Returns:
        match_df: DataFrame with CellBarcode, AssignedCellState, Similarity
    """
    import networkx as nx
    import community as community_louvain
    import scipy.sparse as sp
    import numpy as np
    import pandas as pd

    genes = ref_matrix.columns.intersection(adata.var_names)
    if len(genes) == 0:
        raise ValueError("No overlap between reference genes and AnnData var_names.")

    query_X = adata[:, genes].X
    if not sp.issparse(query_X):
        query_X = sp.csr_matrix(query_X)

    """
    from sklearn.neighbors import NearestNeighbors
    knn = NearestNeighbors(n_neighbors=num_neighbors, metric="cosine").fit(query_X)
    knn_graph = knn.kneighbors_graph(query_X, mode="connectivity")
    G = nx.from_scipy_sparse_array(knn_graph)
    """

    from annoy import AnnoyIndex
    neighbor_dict = {}
    f = query_X.shape[1]
    index = AnnoyIndex(f, 'angular')
    for i in range(query_X.shape[0]):
        index.add_item(i, query_X[i].toarray().ravel())
    index.build(100)  # num_trees = 100
    for i in range(query_X.shape[0]):
        neighbor_dict[i] = index.get_nns_by_item(i, num_neighbors)
    G = nx.from_dict_of_lists(neighbor_dict)
    # Run Louvain using hierarchical dendrogram
    dendrogram = community_louvain.generate_dendrogram(G, resolution=resolution)
    level = max(0, min(louvain_level, len(dendrogram) - 1))
    partition = community_louvain.partition_at_level(dendrogram, level)

    cluster_df = pd.DataFrame({'cluster': list(partition.values())}, index=adata.obs_names)
    n_query_partitions = len(set(partition.values()))

    # Reference clustering using Annoy + Louvain
    ref_X = ref_matrix[genes].values
    ref_neighbor_dict = {}
    f_ref = ref_X.shape[1]
    ref_index = AnnoyIndex(f_ref, 'angular')
    for i in range(ref_X.shape[0]):
        ref_index.add_item(i, ref_X[i])
    ref_index.build(100)
    for i in range(ref_X.shape[0]):
        ref_neighbor_dict[i] = ref_index.get_nns_by_item(i, num_neighbors)
    G_ref = nx.from_dict_of_lists(ref_neighbor_dict)
    dendrogram_ref = community_louvain.generate_dendrogram(G_ref, resolution=resolution)
    level_ref = max(0, min(louvain_level, len(dendrogram_ref) - 1))
    ref_partition = community_louvain.partition_at_level(dendrogram_ref, level_ref)
    n_ref_partitions = len(set(ref_partition.values()))

    print(f"number of reference partitions {n_ref_partitions}, number of query partitions {n_query_partitions}")

    centroids = []
    cluster_ids = []

    for cluster_id in sorted(cluster_df['cluster'].unique()):
        cell_idx = cluster_df[cluster_df['cluster'] == cluster_id].index
        rows = [adata.obs_names.get_loc(bc) for bc in cell_idx]
        subset = query_X[rows, :]
        centroid = subset.mean(axis=0).A1
        centroids.append(centroid)
        cluster_ids.append(cluster_id)

    centroids = np.vstack(centroids)

    # Correlation to reference
    centroid_norm = (centroids - centroids.mean(axis=1, keepdims=True)) / centroids.std(axis=1, keepdims=True)
    ref_dense = ref_matrix[genes].values
    ref_norm = (ref_dense - ref_dense.mean(axis=1, keepdims=True)) / ref_dense.std(axis=1, keepdims=True)

    centroid_norm = np.nan_to_num(centroid_norm)
    ref_norm = np.nan_to_num(ref_norm)

    corr_matrix = np.dot(centroid_norm, ref_norm.T) / centroid_norm.shape[1]

    best_idx = np.argmax(corr_matrix, axis=1)
    best_labels = ref_matrix.index[best_idx]
    best_scores = corr_matrix[np.arange(len(best_idx)), best_idx]

    records = []
    for cid, label, score in zip(cluster_ids, best_labels, best_scores):
        barcodes = cluster_df[cluster_df['cluster'] == cid].index
        for bc in barcodes:
            records.append({
                'CellBarcode': bc,
                ref_name: label,
                'Similarity': score
            })

    return pd.DataFrame(records)

if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description='Compute cellHarmony from h5 files')
    parser.add_argument('--h5dir', type=str, default=None, help='the path to folder of h5 files')
    parser.add_argument('--refdir', type=str, default=None, help='cellHarmony reference states and genes')
    parser.add_argument('--outdir', type=str, default='output', help='output dir for the output file')
    parser.add_argument('--h5ad', type=str, default=None, help='existing h5ad')
    parser.add_argument('--cptt', action='store_true', help='export a dense tsv for ref gene normalized exp')
    parser.add_argument('--export_h5ad', action='store_true', help='export an h5ad with all counts and normalized exp')
    parser.add_argument('--min_genes', type=int, default=200, help='min_genes for scanpy QC')
    parser.add_argument('--min_cells', type=int, default=None, help='min_cells gene filter; default None = never exclude features')
    parser.add_argument('--min_counts', type=int, default=500, help='min_counts for scanpy QC')
    parser.add_argument('--mit_percent', type=int, default=10, help='mit_percent for scanpy QC')
    parser.add_argument('--generate_umap', action='store_true', help='generate UMAP and marker analysis')
    parser.add_argument('--umap_features', type=str, default='markers', choices=['markers', 'reference'],
                        help="features the UMAP is built from: 'markers' (default, unchanged) uses the "
                             "top query-derived Wilcoxon markers per reference state; 'reference' uses "
                             "the reference marker genes themselves")
    parser.add_argument('--umap_init', type=str, default='spectral',
                        choices=['spectral', 'random', 'pca'],
                        help="UMAP initialization. 'spectral' (default, unchanged) runs ARPACK "
                             "through scipy.sparse.linalg.eigsh, which segfaults above roughly "
                             "500,000 cells under scipy 1.17.1. 'random' skips that solver.")
    parser.add_argument('--export_umap', action='store_true',
                        help='write umap_coordinates.txt from coordinates the input h5ad already '
                             'carries, without recomputing a UMAP')
    parser.add_argument('--save_adata', action='store_true', help='save updated AnnData object')
    parser.add_argument('--unsupervised_cluster', action='store_true', help='perform unsupervised clustering analysis')
    parser.add_argument('--resolution', type=float, default=0.5, help='Leiden clustering resolution (default 0.5)')
    parser.add_argument('--append_obs', type=str, default=None, help='Field in .obs to append to the cell barcode (e.g., donor_id)')
    parser.add_argument('--alignment_mode', type=str, default="cosine", help='Alignment mode: "cosine" or "classic"')
    parser.add_argument('--align_cutoff', type=float, default=None, help='Exclude cells with AlignmentScore below this threshold (default: include all)')
    parser.add_argument("--gene_translation",type=str, default=None, help='Optional two-column TSV mapping file (e.g. Ensembl→Symbol) for gene ID translation')
    parser.add_argument('--reference_genes_only', action='store_true',
                        help='Read only the genes present in the reference from --h5ad. Alignment '
                             'uses the shared genes anyway, so this avoids loading a large matrix '
                             'in full. Drops layers.')
    parser.add_argument('--metacell-align', action='store_true', help='Aggregate cells into metacells prior to alignment')
    parser.add_argument('--metacell-target-size', type=int, default=50, help='Target number of cells per metacell')
    parser.add_argument('--metacell-min-size', type=int, default=25, help='Minimum cells per metacell')
    parser.add_argument('--metacell-max-size', type=int, default=100, help='Maximum cells per metacell')
    parser.add_argument('--metacell-algorithm', type=str, default='kmeans', choices=['kmeans', 'leiden', 'louvain', 'random'], help='Clustering algorithm for metacell construction')
    parser.add_argument('--metacell-neighbors', type=int, default=30, help='Number of neighbors for metacell graph construction')
    parser.add_argument('--metacell-hvg', type=int, default=3000, help='Number of highly variable genes for metacell clustering')
    parser.add_argument('--metacell-pcs', type=int, default=50, help='Number of PCs for metacell clustering')
    parser.add_argument('--metacell-random-count', type=int, default=50, help='Metacells per group when using random aggregation')
    parser.add_argument('--metacell-random-cells', type=int, default=5, help='Cells per metacell for random aggregation')
    parser.add_argument('--metacell-random-replacement', action='store_true', help='Sample cells with replacement for random metacells')
    parser.add_argument('--metacell-random-state', type=int, default=0, help='Random state for metacell construction')
    parser.add_argument('--ambient_correct_cutoff', type=str, default=None, help="Apply ambient RNA correction with the specified contamination fraction (rho) or 'auto'.")
    parser.add_argument('--concat_on_disk', action='store_true', help='Concatenate inputs on disk to reduce peak memory usage')
    parser.add_argument('--concat_batch_size', type=int, default=50, help='Batch size for on-disk concatenation (default: 50)')
    parser.add_argument('--verbose_import', action='store_true', help='Log per-sample import timings during input loading')
    parser.add_argument('--sparse_stream', type=str, default=None,
                        help="Read the cells x genes matrix from an altanalyze3 sparse stream "
                             "(sparse_stream.py): a path, a named pipe, or - for standard input. "
                             "An obs column 'Library' sets the ambient correction unit.")
    parser.add_argument('--pseudobulk_sample_col', type=str, default=None,
                        help="After alignment, sum the aligned cells into sample x cell-state "
                             "pseudobulks (aggregate.pseudobulk_h5ad) with this obs column as the "
                             "sample; writes pseudobulk_counts.h5ad and no single-cell h5ad.")
    parser.add_argument('--pseudobulk_min_cells', type=int, default=10,
                        help='Minimum cells per pseudobulk (default 10, as pseudobulk_h5ad).')
    parser.add_argument('--pseudobulk_layers', type=str, default="",
                        help="Comma-separated extra layers to sum, e.g. soupx_raw for the "
                             "uncorrected counts after ambient correction.")
    parser.add_argument('--deconvolution', type=str, default=None,
                        help="Bulk RNA-seq counts table: genes as rows, samples as columns, gene IDs "
                             "in the first column (tab-delimited; .csv comma-delimited), or an h5ad "
                             "of samples x genes. Instead of aligning cells, scores each sample "
                             "against every --refdir cell state with the --alignment_mode metric "
                             "(cosine similarity, or Pearson for classic) and writes "
                             "cellHarmony_deconvolution_scores.txt (cell states x samples). "
                             "Honours --gene_translation; cell QC options do not apply.")

    args = parser.parse_args()

    h5_directory = args.h5dir
    cellharmony_ref = args.refdir
    output_dir = args.outdir
    h5ad_file = args.h5ad
    export_cptt = args.cptt
    export_h5ad = args.export_h5ad
    min_genes = args.min_genes
    min_cells = args.min_cells
    min_counts = args.min_counts
    mit_percent = args.mit_percent
    generate_umap = args.generate_umap
    umap_features = args.umap_features
    umap_init = args.umap_init
    export_umap = args.export_umap
    save_adata = args.save_adata
    alignment_mode = args.alignment_mode
    unsupervised_cluster = args.unsupervised_cluster
    leiden_resolution = args.resolution
    append_obs_field = args.append_obs
    align_cutoff = args.align_cutoff
    gene_translation = args.gene_translation
    metacell_align = args.metacell_align
    metacell_target = args.metacell_target_size
    metacell_min = args.metacell_min_size
    metacell_max = args.metacell_max_size
    metacell_algorithm = args.metacell_algorithm
    metacell_neighbors = args.metacell_neighbors
    metacell_hvg = args.metacell_hvg
    metacell_pcs = args.metacell_pcs
    metacell_random_count = args.metacell_random_count
    metacell_random_cells = args.metacell_random_cells
    metacell_random_replacement = args.metacell_random_replacement
    metacell_random_state = args.metacell_random_state
    ambient_correct_cutoff = args.ambient_correct_cutoff
    concat_on_disk = args.concat_on_disk
    concat_batch_size = args.concat_batch_size
    verbose_import = args.verbose_import

    sparse_stream = args.sparse_stream
    if sparse_stream and (h5ad_file or h5_directory):
        print("--sparse_stream replaces --h5dir and --h5ad; pass it alone.")
        sys.exit(1)
    deconvolution = args.deconvolution
    if deconvolution and (h5ad_file or h5_directory or sparse_stream):
        print("--deconvolution replaces --h5dir, --h5ad and --sparse_stream; pass it alone.")
        sys.exit(1)
    if deconvolution and not cellharmony_ref:
        print("--deconvolution needs a --refdir reference.")
        sys.exit(1)

    if h5ad_file or sparse_stream or deconvolution:
        h5_files = []
    else:
        if not h5_directory:
            print("No --h5dir, --h5ad, --sparse_stream or --deconvolution provided.")
            sys.exit()
        h5_files = get_h5_and_mtx_files(h5_directory)

    if len(h5_files) == 0:
        if not (h5ad_file or sparse_stream or deconvolution):
            print("No compatible h5, h5ad or .mtx files identified")
            sys.exit()

    log_dir = os.path.join(output_dir, "logs")
    os.makedirs(log_dir, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")
    log_path = os.path.join(log_dir, f"cellHarmony-lite_{timestamp}.log")
    log_file = open(log_path, "w")
    log_file.write("# cellHarmony_lite run parameters\n")
    log_file.write(f"command = {' '.join(sys.argv)}\n")
    for key, value in sorted(vars(args).items()):
        log_file.write(f"{key} = {value}\n")
    log_file.write("\n")
    log_file.flush()

    stdout_orig, stderr_orig = sys.stdout, sys.stderr
    sys.stdout = Tee(stdout_orig, log_file)
    sys.stderr = Tee(stderr_orig, log_file)

    try:
        if deconvolution:
            deconvolve_bulk(deconvolution, cellharmony_ref, output_dir=output_dir,
                            alignment_mode=alignment_mode, gene_translation_file=gene_translation)
        else:
            stream_adata = None
            if sparse_stream:
                from altanalyze3.components.cellHarmony.sparse_stream import read_sparse_stream
                stream_start = time.time()
                stream_adata = read_sparse_stream(sparse_stream)
                print(f"[stream] read {stream_adata.n_obs:,} cells x {stream_adata.n_vars:,} genes "
                      f"in {time.time() - stream_start:.1f}s")
            pseudobulk_sample_col = args.pseudobulk_sample_col
            result = combine_and_align_h5(
                adata=stream_adata,
                return_adata=bool(pseudobulk_sample_col),
                h5_files=h5_files,
                h5ad_file=h5ad_file,
                reference_genes_only=args.reference_genes_only,
                cellharmony_ref=cellharmony_ref,
                output_dir=output_dir,
                export_cptt=export_cptt,
                export_h5ad=export_h5ad,
                min_genes=min_genes,
                min_cells=min_cells,
                min_counts=min_counts,
                mit_percent=mit_percent,
                generate_umap=generate_umap,
                umap_features=umap_features,
                umap_init=umap_init,
                export_umap=export_umap,
                save_adata=save_adata,
                unsupervised_cluster=unsupervised_cluster,
                leiden_resolution=leiden_resolution,
                append_obs_field=append_obs_field,
                alignment_mode=alignment_mode,
                min_alignment_score=align_cutoff,
                gene_translation_file=gene_translation,
                metacell_align=metacell_align,
                metacell_target_size=metacell_target,
                metacell_min_size=metacell_min,
                metacell_max_size=metacell_max,
                metacell_algorithm=metacell_algorithm,
                metacell_neighbors=metacell_neighbors,
                metacell_hvg=metacell_hvg,
                metacell_pcs=metacell_pcs,
                metacell_random_count=metacell_random_count,
                metacell_random_cells=metacell_random_cells,
                metacell_random_replacement=metacell_random_replacement,
                metacell_random_state=metacell_random_state,
                ambient_correct_cutoff=ambient_correct_cutoff,
                concat_on_disk=concat_on_disk,
                concat_batch_size=concat_batch_size,
                verbose_import=verbose_import
            )
            if pseudobulk_sample_col:
                from altanalyze3.components.aggregate.pseudobulk_h5ad import build_pseudobulk_from_adata
                del stream_adata
                _, aligned = result
                ref_name = os.path.basename(cellharmony_ref)[:-4]
                if pseudobulk_sample_col not in aligned.obs.columns:
                    raise KeyError(f"--pseudobulk_sample_col '{pseudobulk_sample_col}' is not an obs column; "
                                   f"obs holds {list(aligned.obs.columns)}")
                build_pseudobulk_from_adata(
                    aligned,
                    cluster_col=ref_name,
                    sample_col=pseudobulk_sample_col,
                    output_h5ad=Path(output_dir) / "pseudobulk_counts.h5ad",
                    min_cells=args.pseudobulk_min_cells,
                    count_layer="counts",
                    extra_layers=[n.strip() for n in args.pseudobulk_layers.split(",") if n.strip()],
                )
    finally:
        sys.stdout.flush()
        sys.stderr.flush()
        sys.stdout = stdout_orig
        sys.stderr = stderr_orig
        log_file.close()
        print(f"[INFO] cellHarmony_lite log written to {log_path}")
